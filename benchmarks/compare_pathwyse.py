#!/usr/bin/env python3
"""Run PathWyse on an instance and verify against a known optimal value.

Usage:
    # Auto-lookup optimal from optimal.csv:
    python benchmarks/compare_pathwyse.py benchmarks/instances/spprclib/B-n45-k6-54.sppcc

    # Supply expected optimal explicitly:
    python benchmarks/compare_pathwyse.py \
        benchmarks/instances/spprclib/B-n45-k6-54.sppcc --expected -74278

    # Run all instances in a directory:
    python benchmarks/compare_pathwyse.py benchmarks/instances/spprclib/

    # Custom PathWyse binary:
    python benchmarks/compare_pathwyse.py --pathwyse-bin /path/to/pathwyse <instance>

    # PWBucket, with PathWyse's suggested settings for cyclic networks:
    python benchmarks/compare_pathwyse.py --algo PWBucket <instance>

    # Multiple capacities (CAPACITY : Q_1 .. Q_m) become m CAP resources:
    python benchmarks/compare_pathwyse.py benchmarks/instances/multicap/roberti/m5/

Edge resource rows (EDGE_LIMIT, EDGE_RESOURCE_SECTION, NODE_AMOUNT_SECTION and
TRAVEL_COST_SCALE, docs/quickref.md) become one TIME resource each, after the
capacity rows: PathWyse's CAP resource counts node consumption only, TIME counts
the arc's and the node's. A row with no limit (1e17 or more) constrains nothing
and is left out. PathWyse's answer is checked: its tour must be elementary, keep
every row of the instance, and cost what PathWyse says it does.

Environment:
    PATHWYSE_BIN  — override PathWyse binary location
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).parent
DEFAULT_PATHWYSE_BIN = SCRIPT_DIR / ".pathwyse" / "bin" / "pathwyse"


def _euc2d(x1: float, y1: float, x2: float, y2: float) -> int:
    """EUC_2D distance (TSPLIB convention: nint)."""
    return int(math.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2) + 0.5)


NO_EDGE_ROW_LIMIT = 1e17  # kNoEdgeRowLimit (src/core/problem.h): a limit this large is none

# OPLib's keys, which the C++ reader takes (docs/quickref.md) and this one does
# not: read past, a COST_LIMIT would be dropped and its instance solved unlimited.
UNSUPPORTED = ("COST_LIMIT", "NODE_SCORE_SECTION")
# Sections whose data is not read, as the C++ reader's kSkippedSections.
SKIPPED_SECTIONS = (
    "DISPLAY_DATA_SECTION",
    "EDGE_DATA_SECTION",
    "FIXED_EDGES_SECTION",
    "TOUR_SECTION",
)


def _parse_edge_rows(
    filepath: Path,
    header: dict[str, str],
    sections: dict[str, list[str]],
    distance: list[list[float]],
) -> tuple[list[float], list[list[list[float]]], list[list[float]]]:
    """(limits, amounts[r][i][j], node_amounts[i][r]) of the edge resource rows.

    As the C++ reader (src/core/io.cpp) reads them: "r SCALE f" makes edge
    {i, j}'s amount f times the distance of i < j, "r i j l" lists one edge
    (both directions), every edge not listed 0; ids 1-based. NODE_AMOUNT_SECTION
    is one line per node, in order, the depot's included.
    """
    limits = [float(x) for x in header["EDGE_LIMIT"].split()] if "EDGE_LIMIT" in header else []
    for name in ("EDGE_RESOURCE_SECTION", "NODE_AMOUNT_SECTION"):
        if name in sections and not limits:
            raise ValueError(f"{filepath}: {name} without EDGE_LIMIT")
    amounts = _edge_amounts(filepath, sections.get("EDGE_RESOURCE_SECTION", []), limits, distance)
    n = len(distance)
    node_amounts = [[0.0] * len(limits) for _ in range(n)]
    if "NODE_AMOUNT_SECTION" in sections:
        node_lines = sections["NODE_AMOUNT_SECTION"]
        if len(node_lines) != n:
            raise ValueError(f"{filepath}: NODE_AMOUNT_SECTION has {len(node_lines)} lines")
        for v, line in enumerate(node_lines):
            parts = line.split()
            if int(parts[0]) != v + 1 or len(parts) != len(limits) + 1:
                raise ValueError(f"{filepath}: NODE_AMOUNT_SECTION line {line!r}")
            node_amounts[v] = [float(x) for x in parts[1:]]
    return limits, amounts, node_amounts


def _edge_amounts(
    filepath: Path, lines: list[str], limits: list[float], distance: list[list[float]]
) -> list[list[list[float]]]:
    """amounts[r][i][j] from EDGE_RESOURCE_SECTION's lines (_parse_edge_rows)."""
    n = len(distance)
    amounts = [[[0.0] * n for _ in range(n)] for _ in limits]
    forms: list[str | None] = [None] * len(limits)
    listed: set[tuple[int, int, int]] = set()  # (r, -1, -1) for a SCALE line
    where = f"{filepath}: EDGE_RESOURCE_SECTION line"
    for line in lines:
        parts = line.split()
        form = "SCALE" if len(parts) == 3 and parts[1] == "SCALE" else "edges"
        if form == "edges" and len(parts) != 4:
            raise ValueError(f"{where} {line!r}")
        r = int(parts[0]) - 1
        if not 0 <= r < len(limits) or forms[r] not in (None, form) or (r, -1, -1) in listed:
            raise ValueError(f"{where} {line!r}: bad or repeated row")
        forms[r] = form
        if form == "SCALE":
            listed.add((r, -1, -1))
            f = float(parts[2])
            for i in range(n):
                for j in range(i + 1, n):
                    amounts[r][i][j] = amounts[r][j][i] = f * distance[i][j]
            continue
        i, j = sorted((int(parts[1]) - 1, int(parts[2]) - 1))
        if not 0 <= i < j < n or (r, i, j) in listed:
            raise ValueError(f"{where} {line!r}: bad or repeated edge")
        listed.add((r, i, j))
        amounts[r][i][j] = amounts[r][j][i] = float(parts[3])
    if None in forms:
        row = forms.index(None) + 1
        raise ValueError(f"{filepath}: EDGE_RESOURCE_SECTION has no line for row {row}")
    return amounts


def parse_tsplib(filepath: Path) -> dict[str, Any]:  # noqa: C901 - one linear pass per TSPLIB section
    """Parse a TSPLIB-format .sppcc or .vrp file.

    Handles two variants:
    - SPPRCLIB .sppcc: EDGE_WEIGHT_SECTION (full matrix) + NODE_WEIGHT_SECTION
    - Roberti .vrp: NODE_COORD_SECTION (EUC_2D) + PROFIT_SECTION
    and the edge resource rows of either (_parse_edge_rows). "dist" is the
    travel cost: the distance times TRAVEL_COST_SCALE (1 by default).
    """
    with open(filepath) as f:
        lines = f.readlines()

    # Parse into sections
    header: dict[str, str] = {}
    sections: dict[str, list[str]] = {}
    current_section = None

    section_names = {
        "NODE_COORD_SECTION",
        "DEMAND_SECTION",
        "DEPOT_SECTION",
        "EDGE_WEIGHT_SECTION",
        "NODE_WEIGHT_SECTION",
        "PROFIT_SECTION",
        "EDGE_RESOURCE_SECTION",
        "NODE_AMOUNT_SECTION",
        *SKIPPED_SECTIONS,
    }

    for raw_line in lines:
        line = raw_line.strip()
        if not line:
            continue
        if line == "EOF":
            break
        if line.split(":")[0].strip() in UNSUPPORTED:
            raise ValueError(f"{filepath}: {line.split(':')[0].strip()} is not supported here")

        # Check for section headers
        if line in section_names:
            current_section = line
            sections[current_section] = []
            continue
        if re.fullmatch(r"[A-Z_]+_SECTION", line):
            raise ValueError(f"{filepath}: unknown section {line}")

        # A "KEY : value" header line terminates any open section
        # Keys contain only uppercase letters, underscores, digits
        pos = line.find(":")
        if pos != -1:
            key_candidate = line[:pos].strip()
            if re.fullmatch(r"[A-Z][A-Z_0-9]*", key_candidate):
                header[key_candidate] = line[pos + 1 :].strip()
                current_section = None
                continue

        if current_section is not None:
            sections[current_section].append(line)

    n = int(header.get("DIMENSION", 0))
    # One bound per capacity resource: "CAPACITY : Q" or "CAPACITY : Q_1 .. Q_m"
    capacities = [float(x) for x in header.get("CAPACITY", "0").split()]
    m = len(capacities)
    name = header.get("NAME", filepath.stem)
    comment = header.get("COMMENT", "")

    # Build distance matrix
    dist: list[list[float]] = [[0.0] * n for _ in range(n)]

    if "EDGE_WEIGHT_SECTION" in sections:
        # Full matrix (SPPRCLIB .sppcc), or a lower triangle (the survey and
        # drone instances): row by row, with or without the diagonal
        numbers: list[float] = []
        for line in sections["EDGE_WEIGHT_SECTION"]:
            numbers.extend(float(x) for x in line.split())
        weight_format = header.get("EDGE_WEIGHT_FORMAT", "FULL_MATRIX")
        if weight_format == "FULL_MATRIX":
            assert len(numbers) == n * n, f"Expected {n * n} edge weights, got {len(numbers)}"
            for i in range(n):
                for j in range(n):
                    dist[i][j] = numbers[i * n + j]
        elif weight_format in ("LOWER_ROW", "LOWER_DIAG_ROW"):
            diagonal = 1 if weight_format == "LOWER_DIAG_ROW" else 0
            needed = n * (n - 1) // 2 + diagonal * n
            assert len(numbers) == needed, f"Expected {needed} edge weights, got {len(numbers)}"
            k = 0
            for i in range(n):
                for j in range(i + diagonal):
                    dist[i][j] = dist[j][i] = numbers[k]
                    k += 1
        else:
            raise ValueError(f"{filepath}: EDGE_WEIGHT_FORMAT {weight_format} is not supported")
    elif "NODE_COORD_SECTION" in sections:
        # EUC_2D coordinates
        coords: list[tuple[float, float]] = []
        for line in sections["NODE_COORD_SECTION"]:
            parts = line.split()
            coords.append((float(parts[1]), float(parts[2])))
        for i in range(n):
            for j in range(n):
                if i != j:
                    dist[i][j] = _euc2d(coords[i][0], coords[i][1], coords[j][0], coords[j][1])

    # Node weights / profits (PathWyse node_cost = -profit)
    # SPPRCLIB: NODE_WEIGHT_SECTION has costs (positive = cost, negative = profit)
    #           -> node_cost for PathWyse = node_weight (already cost)
    # Roberti:  PROFIT_SECTION has positive profits
    #           -> node_cost for PathWyse = -profit
    node_costs: list[float] = [0.0] * n

    if "NODE_WEIGHT_SECTION" in sections:
        values: list[float] = []
        for line in sections["NODE_WEIGHT_SECTION"]:
            values.extend(float(x) for x in line.split())
        for i in range(n):
            node_costs[i] = values[i]
    elif "PROFIT_SECTION" in sections:
        for line in sections["PROFIT_SECTION"]:
            parts = line.split()
            idx = int(parts[0]) - 1  # 1-indexed
            profit = float(parts[1])
            if 0 <= idx < n:
                node_costs[idx] = -profit  # PathWyse: cost = -profit

    # Demands (1-indexed in TSPLIB): "node d_1 .. d_m", one column per capacity
    demands: list[list[float]] = [[0.0] * m for _ in range(n)]
    if "DEMAND_SECTION" in sections:
        for line in sections["DEMAND_SECTION"]:
            parts = line.split()
            if len(parts) != m + 1:
                raise ValueError(
                    f"{filepath}: demand line {line!r} has {len(parts) - 1} values, "
                    f"expected {m} (one per CAPACITY)"
                )
            idx = int(parts[0]) - 1
            if 0 <= idx < n:
                demands[idx] = [float(x) for x in parts[1:]]

    # Depot (0-indexed)
    depot = 0
    if "DEPOT_SECTION" in sections:
        for line in sections["DEPOT_SECTION"]:
            d = int(line.strip())
            if d >= 1:
                depot = d - 1
                break

    # Depot demand = 0
    demands[depot] = [0.0] * m

    # SCALE amounts are of the distance before TRAVEL_COST_SCALE
    edge_limits, edge_amounts, edge_node_amounts = _parse_edge_rows(
        filepath, header, sections, dist
    )
    if "TRAVEL_COST_SCALE" in header:
        c = float(header["TRAVEL_COST_SCALE"])
        dist = [[c * d for d in row] for row in dist]

    return {
        "name": name,
        "comment": comment,
        "dimension": n,
        "capacities": capacities,
        "dist": dist,
        "node_costs": node_costs,
        "demands": demands,
        "depot": depot,
        "edge_limits": edge_limits,
        "edge_amounts": edge_amounts,
        "edge_node_amounts": edge_node_amounts,
    }


def _needs_scaling(data: dict[str, Any]) -> int:
    """Determine scale factor for PathWyse (which uses integer arithmetic).

    Returns 1000 if fractional values are present, 1 otherwise.
    """
    for v in data["node_costs"]:
        if v != int(v):
            return 1000
    for row in data["dist"]:
        for v in row:
            if v != int(v):
                return 1000
    return 1


def convert_to_pathwyse(data: dict[str, Any], output_path: Path) -> int:
    """Write PathWyse native format from parsed TSPLIB data.

    Returns the scale factor applied (1 if none). PathWyse uses int costs,
    so fractional values are scaled up. Divide PathWyse objective by this
    factor to get the real value.
    """
    n = data["dimension"]
    capacities: list[float] = data["capacities"]
    demands: list[list[float]] = data["demands"]
    m = len(capacities)
    scale = _needs_scaling(data)
    depot = data.get("depot", 0)
    edge_rows = limited_edge_rows(data)
    edge_node_amounts: list[list[float]] = data.get("edge_node_amounts", [])

    # Capacities, demands and the edge rows' limits and amounts are resource
    # values, which PathWyse reads as integers and which are not scaled:
    # refuse a fractional one.
    for v in [*capacities, *(d for row in demands for d in row)]:
        if v != int(v):
            raise ValueError(f"{data['name']}: fractional capacity or demand {v}")
    _check_edge_rows(data, edge_rows)

    with open(output_path, "w") as f:
        f.write(f"NAME : {data['name']}\n")
        f.write(f"COMMENT : {data['comment']}\n")
        f.write(f"SIZE : {n}\n")
        f.write("DIRECTED : 1\n")
        f.write("CYCLIC : 1\n")
        f.write(f"ORIGIN : {depot}\n")
        f.write(f"DESTINATION : {depot}\n")
        # One CAP resource per capacity row, each bounded by its own capacity,
        # then one TIME resource per limited edge row (CAP ignores arcs)
        resources = m + len(edge_rows)
        f.write(f"RESOURCES : {resources}\n")
        f.write(f"RES_NAMES : {' '.join(str(r) for r in range(resources))}\n")
        f.write("RES_TYPE\n")
        for r in range(m):
            f.write(f"{r} CAP\n")
        f.writelines(f"{m + k} TIME\n" for k in range(len(edge_rows)))
        f.write("END\n")
        f.write("RES_BOUND\n")
        for r in range(m):
            f.write(f"{r} 0 {int(capacities[r])}\n")
        # The depot is on every tour: its node amount comes off the limit, and
        # it is written as 0 (PathWyse splits it between origin and destination)
        f.writelines(
            f"{m + k} 0 {int(data['edge_limits'][r]) - int(edge_node_amounts[depot][r])}\n"
            for k, r in enumerate(edge_rows)
        )
        f.write("END\n")

        # Edge costs (scaled to int)
        f.write("EDGE_COST\n")
        dist = data["dist"]
        for i in range(n):
            for j in range(n):
                f.write(f"{i} {j} {int(round(dist[i][j] * scale))}\n")
        f.write("END\n")

        # Node costs (scaled to int)
        f.write("NODE_COST\n")
        for i in range(n):
            f.write(f"{i} {int(round(data['node_costs'][i] * scale))}\n")
        f.write("END\n")

        # Node consumption (demands — resource values, not scaled)
        f.write("NODE_CONSUMPTION\n")
        for r in range(m):
            for i in range(n):
                f.write(f"{r} {i} {int(demands[i][r])}\n")
        f.writelines(
            f"{m + k} {i} {0 if i == depot else int(edge_node_amounts[i][r])}\n"
            for k, r in enumerate(edge_rows)
            for i in range(n)
        )
        f.write("END\n")

        f.writelines(_edge_consumption(data, edge_rows, m))

    return scale


def _check_edge_rows(data: dict[str, Any], edge_rows: list[int]) -> None:
    """Refuse a fractional or negative limit or amount of a row written to PathWyse."""
    n = data["dimension"]
    for r in edge_rows:
        values = [
            data["edge_limits"][r],
            *(data["edge_amounts"][r][i][j] for i in range(n) for j in range(n) if i != j),
            *(a[r] for a in data["edge_node_amounts"]),
        ]
        for v in values:
            if v != int(v) or v < 0:
                raise ValueError(
                    f"{data['name']}: fractional or negative limit or amount {v} "
                    f"in edge row {r + 1}"
                )
        # The depot's amount comes off the limit (convert_to_pathwyse): a bound
        # below 0 would make every tour break the row.
        depot_amount = data["edge_node_amounts"][data.get("depot", 0)][r]
        if depot_amount > data["edge_limits"][r]:
            raise ValueError(
                f"{data['name']}: the depot's amount {depot_amount} is over the limit "
                f"{data['edge_limits'][r]} of edge row {r + 1}"
            )


def _edge_consumption(data: dict[str, Any], edge_rows: list[int], m: int) -> list[str]:
    """The EDGE_CONSUMPTION block, none without edge rows (the file stays as it was).

    Both directions of every edge, per row (resource m + k).
    """
    if not edge_rows:
        return []
    n = data["dimension"]
    amounts: list[list[list[float]]] = data["edge_amounts"]
    lines = [
        f"{m + k} {i} {j} {int(amounts[r][i][j])}\n"
        for k, r in enumerate(edge_rows)
        for i in range(n)
        for j in range(n)
        if i != j
    ]
    return ["EDGE_CONSUMPTION\n", *lines, "END\n"]


def limited_edge_rows(data: dict[str, Any]) -> list[int]:
    """The edge rows with a limit, as written to PathWyse; one without constrains nothing."""
    return [r for r, lim in enumerate(data.get("edge_limits", [])) if lim < NO_EDGE_ROW_LIMIT]


def check_tour(data: dict[str, Any], tour: list[int], obj: float, scale: int = 1) -> str:
    """Why PathWyse's tour is wrong for the original instance, or "" if it is right.

    The tour runs from the depot to PathWyse's copy of it (node n). It must
    visit no customer twice, keep every capacity row and every edge row (the
    depot's node amount counted once), and its travel cost plus node costs
    (the depot's once) must be obj, PathWyse's unscaled objective: within
    0.01, plus half a unit of scale per cost PathWyse rounded.
    """
    n = data["dimension"]
    depot = data.get("depot", 0)
    nodes = [depot if v == n else v for v in tour]
    if len(nodes) < 2 or nodes[0] != depot or nodes[-1] != depot:
        return f"tour {tour} does not run from the depot to the depot"
    if not all(0 <= v < n for v in nodes):
        return f"tour {tour} has a node outside 0..{n}"
    visited = nodes[1:-1]
    if depot in visited or len(set(visited)) != len(visited):
        return f"tour {tour} visits a node twice"
    on_tour = [depot, *visited]
    # Not zip(strict=...): run_pathwyse_reference.sh runs this with the system
    # python3, which may be older than 3.10.
    arcs = [(nodes[i], nodes[i + 1]) for i in range(len(nodes) - 1)]
    tol = 1e-6
    for k, cap in enumerate(data["capacities"]):
        load = sum(data["demands"][v][k] for v in on_tour)
        if load > cap + tol:
            return f"capacity row {k + 1}: load {load:g} > {cap:g}"
    for r, limit in enumerate(data.get("edge_limits", [])):
        used = sum(data["edge_amounts"][r][i][j] for i, j in arcs) + sum(
            data["edge_node_amounts"][v][r] for v in on_tour
        )
        if used > limit + tol:
            return f"edge row {r + 1}: amount {used:g} > {limit:g}"
    cost = sum(data["dist"][i][j] for i, j in arcs) + sum(data["node_costs"][v] for v in on_tour)
    rounding = 0.0 if scale == 1 else 0.5 / scale * (len(arcs) + len(on_tour))
    if abs(cost - obj) > 0.01 + rounding:
        return f"tour costs {cost:.6g}, PathWyse says {obj:.6g}"
    return ""


def find_pathwyse_bin(override: str | None) -> Path:
    """Resolve PathWyse binary location."""
    if override:
        return Path(override).resolve()
    env = os.environ.get("PATHWYSE_BIN")
    if env:
        return Path(env).resolve()
    return DEFAULT_PATHWYSE_BIN.resolve()


def load_optimal_csv(instance_path: Path) -> float | None:
    """Look up expected optimal value from optimal.csv in the instance's directory."""
    csv_path = instance_path.parent / "optimal.csv"
    if not csv_path.exists():
        return None
    stem = instance_path.stem
    with open(csv_path) as f:
        for row in csv.DictReader(filter(lambda line: not line.startswith("#"), f)):
            if row["instance"] == stem:
                return float(row["optimal"])
    return None


UNKNOWN_REVISION = "unknown"


def _read_stamp(stamp: Path) -> tuple[str, Path, dict[str, str]] | None:
    """(commit, build directory, {path: sha256}) from a provenance stamp, or None if unreadable."""
    try:
        lines = stamp.read_text().splitlines()
    except (OSError, UnicodeDecodeError):
        return None
    if (
        len(lines) < 2
        or not re.fullmatch(r"commit [0-9a-f]{40}", lines[0])
        or not lines[1].startswith("dir /")
    ):
        return None
    digests: dict[str, str] = {}
    for line in lines[2:]:
        # sha256sum / shasum -a 256 lines: "<hex>  <path>" ("<hex> *<path>" in binary mode)
        match = re.fullmatch(r"([0-9a-f]{64}) [ *](.+)", line)
        if match is None:
            return None
        digests[match.group(2)] = match.group(1)
    return lines[0].removeprefix("commit "), Path(lines[1].removeprefix("dir ")), digests


def pathwyse_revision(pw_bin: Path) -> str:
    """Commit the binary was built at, as its provenance stamp proves it, or "unknown".

    setup_pathwyse.sh writes the stamp, <binary>.provenance, after building at
    the pinned commit: the commit, the directory it was built in, and the
    sha256 of each file a run uses (paths relative to that directory: the
    binary, the shared library it loads, ../pathwyse.set). The commit stands
    only while the binary is listed and every listed file still hashes as
    recorded, so a binary rebuilt or a file changed since then is "unknown",
    whatever the checkout's HEAD is. So is a binary moved or copied out of its
    build directory: it loads the library through an absolute rpath to that
    directory, not the copy beside it.
    """
    pw_bin = pw_bin.resolve()
    stamp = _read_stamp(pw_bin.with_name(pw_bin.name + ".provenance"))
    if stamp is None:
        return UNKNOWN_REVISION
    commit, build_dir, digests = stamp
    if pw_bin.parent != build_dir.resolve() or pw_bin.name not in digests:
        return UNKNOWN_REVISION
    for rel, digest in digests.items():
        try:
            actual = hashlib.sha256((pw_bin.parent / rel).read_bytes()).hexdigest()
        except OSError:
            return UNKNOWN_REVISION
        if actual != digest:
            return UNKNOWN_REVISION
    return commit


# Overrides of the checkout's own pathwyse.set, per algorithm. PWDefault runs
# with pathwyse.set as shipped, as the paper's rows did; PWBucket with the
# settings PathWyse 1.1.0 suggests for cyclic networks
# (docs/documentation/SUGGESTED_SETTINGS.md).
ALGO_SETTINGS: dict[str, dict[str, str]] = {
    "PWDefault": {},
    "PWBucket": {
        "algo_names": "PWBucket",
        "algo_active": "1",
        "algo/default/autoconfig": "1",
        "algo/default/search": "bidirectional",
        "algo/default/parallel": "1",
        "algo/default/compare_unreachables": "1",
        "algo/default/ng": "standard",
        "algo/default/ng/set_size": "8",
        "algo/default/dssr": "restricted",
        "algo/default/join/type": "bucket_node",
        "algo/bucket/size_mode": "min_res_consumption",
    },
}


def needs_unit_buckets(algo: str, data: dict[str, Any] | None) -> bool:
    """True if PWBucket's min_res_consumption bucket size would be 0.

    PWBucket buckets on resource 0 (the first capacity row) with the smallest
    demand of a customer as bucket size, and divides by it: a customer with
    zero row-0 demand (G-n262-k25-316 has 12) makes it fail. Such instances
    run with unit_size buckets instead, and their rows say so.
    """
    if algo != "PWBucket" or data is None:
        return False
    depot = data.get("depot", 0)
    return any(d[0] == 0 for i, d in enumerate(data["demands"]) if i != depot)


def write_settings(pw_bin: Path, algo: str, output_path: Path, unit_buckets: bool = False) -> bool:
    """Write a PathWyse parameter file: the checkout's pathwyse.set with algo's overrides.

    Without a pathwyse.set beside the binary's checkout (a binary installed
    elsewhere), only the overrides are written and PathWyse's built-in
    defaults stand for the rest, as when it finds no parameter file.
    """
    base = pw_bin.parent.parent / "pathwyse.set"
    found = base.is_file()
    lines = base.read_text().splitlines() if found else []
    overrides = dict(ALGO_SETTINGS[algo])
    if unit_buckets:
        overrides["algo/bucket/size_mode"] = "unit_size"
    out: list[str] = []
    for line in lines:
        key = line.split("=", 1)[0].strip() if "=" in line and not line.startswith("#") else ""
        if key in overrides:
            out.append(f"{key} = {overrides.pop(key)}")
        else:
            out.append(line)
    out.extend(f"{key} = {value}" for key, value in overrides.items())
    output_path.write_text("\n".join(out) + "\n")
    return found


def check_answer(result: dict[str, Any], data: dict[str, Any], scale: int) -> None:
    """Mark result WRONG when its tour fails check_tour; a proven one needs a tour.

    Only an Optimal or Feasible answer claims a tour of the instance: a Super
    optimal or NG-route one is a relaxation's (PW_default.cpp, LM_default.cpp),
    whose tour may visit a node twice or break a row, and stays unproven.
    """
    if result["obj"] is None or result["status"] not in TOUR_STATUSES:
        return
    if result["tour"]:
        wrong = check_tour(data, result["tour"], result["obj"], scale)
    else:
        wrong = "no tour" if result["status"] == PROVEN_STATUS else ""
    if wrong:
        result["status"] = f"{WRONG_STATUS}: {result['status']}, {wrong}"


def pathwyse_threads(settings_path: Path) -> int:
    """Threads a PathWyse run with this parameter file uses at most.

    PWDefault and PWBucket run forward and backward labeling in two threads
    when algo/default/parallel is set and the search is bidirectional, else in
    one; algo_parallel runs the active algorithms at once. A key the file
    leaves out has PathWyse 1.1.0's built-in default (src/core/utils/param.cpp).
    """
    settings = {"algo_active": "1", "algo_parallel": "0", "algo/default/parallel": "0"}
    for line in settings_path.read_text().splitlines():
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = line.split("=", 1)
            settings[key.strip()] = value.strip()
    # Flags are read with std::stoi into a bool: anything but 0 is on. A
    # search other than forward or backward is bidirectional.
    search = settings.get("algo/default/search", "bidirectional")
    parallel = int(settings["algo/default/parallel"]) != 0 and search not in ("forward", "backward")
    per_algo = 2 if parallel else 1
    active = sum(1 for a in settings["algo_active"].split(",") if int(a) != 0)
    return per_algo * max(active, 1) if int(settings["algo_parallel"]) != 0 else per_algo


_ANSI = re.compile(r"\x1b\[[0-9;]*m")
_KEY_VALUE = re.compile(r"^\s*([A-Za-z][A-Za-z0-9_ ]*?)\s*:\s*(.*?)\s*$")

# The only PathWyse solution status that proves optimality (src/core/data/path.cpp);
# "Feasible", "Super optimal", "NG-route" and the others are unproven.
PROVEN_STATUS = "Optimal"
# The statuses whose tour check_answer checks against the instance.
TOUR_STATUSES = (PROVEN_STATUS, "Feasible")
# The status of an answer whose tour fails check_tour: "WRONG: <status>, <why>".
WRONG_STATUS = "WRONG"


def _no_result(status: str, output: str = "") -> dict[str, Any]:
    return {"status": status, "obj": None, "tour": [], "time": None, "output": output}


def _text(data: str | bytes | None) -> str:
    """Captured output as text: TimeoutExpired holds bytes even under text=True."""
    if isinstance(data, bytes):
        return data.decode(errors="replace")
    return data or ""


def parse_output(output: str, algo: str) -> dict[str, Any]:
    """Result fields from PathWyse's output; status "ERROR" if it names no status.

    Reads both output styles: "Obj: v" and "PWDefault global time: t" (before
    1.0.0), and the aligned "Obj   : v" and "PWDefault Time   : t" (1.1.0).
    """
    result = _no_result("ERROR")
    for line in _ANSI.sub("", output).split("\n"):
        kv = _KEY_VALUE.match(line)
        if kv is None:
            continue
        key, value = kv.group(1), kv.group(2)
        if key == "Obj":
            result["obj"] = float(value)
        elif key == "Tour":
            result["tour"] = list(map(int, value.split()))
        elif key == "Solution Status":
            result["status"] = value
        elif key in (f"{algo} Time", f"{algo} global time"):
            result["time"] = float(value)
    return result


def run_pathwyse(
    pw_bin: Path,
    instance_path: Path,
    time_limit: int,
    algo: str = "PWDefault",
    settings_path: Path | None = None,
) -> dict[str, Any]:
    """Run PathWyse on an instance and parse the result.

    A run that exits nonzero, or is killed by a signal, is an ERROR whatever it
    printed: its objective and time are not kept, so they cannot be counted.
    """
    cmd = [str(pw_bin), str(instance_path)]
    if settings_path is not None:
        cmd += ["-param", str(settings_path)]
    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=time_limit + 10,
            cwd=str(pw_bin.parent.parent),
        )
    except subprocess.TimeoutExpired as e:
        return _no_result("TIMEOUT", _text(e.stdout) + _text(e.stderr))
    except (OSError, ValueError) as e:
        return _no_result(f"ERROR: {e}")
    output = proc.stdout + proc.stderr
    if proc.returncode < 0:
        return _no_result(f"ERROR: signal {-proc.returncode}", output)
    if proc.returncode != 0:
        return _no_result(f"ERROR: exit {proc.returncode}", output)
    try:
        return {**parse_output(output, algo), "output": output}
    except ValueError as e:  # an unreadable Obj, Tour or time value
        return _no_result(f"ERROR: {e}", output)


def instance_set(instance_path: Path) -> str:
    """Instance set from the path below instances/: e.g. "spprclib" or "multicap/roberti/m5"."""
    parts = instance_path.resolve().parent.parts
    if "instances" in parts:
        below = parts[len(parts) - parts[::-1].index("instances") :]
        if below:
            return "/".join(below)
    text = str(instance_path)
    for known in ("roberti", "spprclib"):
        if known in text:
            return known
    return "unknown"


def convert_instance(instance_path: Path, tmpdir: Path) -> tuple[Path, int, dict[str, Any] | None]:
    """Convert TSPLIB instance to PathWyse format if needed.

    Returns (path_to_use, scale_factor, parsed data or None for a native file).
    """
    suffix = instance_path.suffix.lower()
    if suffix in (".sppcc", ".vrp"):
        data = parse_tsplib(instance_path)
        pw_path = tmpdir / (instance_path.stem + ".pw")
        scale = convert_to_pathwyse(data, pw_path)
        return pw_path, scale, data
    return instance_path, 1, None


def classify(result: dict[str, Any]) -> str:
    """One run's verdict, the same in single-instance and batch mode.

    "OK" / "FAIL": proven optimal, objective equal to / different from the
    expected optimum. "-": proven optimal, no known optimum. "TLIM": timed out.
    "ERR": failed (nonzero exit, unreadable output). "UNPR": finished without
    proving optimality. "BAD": its tour breaks a row of the instance or does
    not cost its objective (check_tour). Only "OK" and "-" count as solved, and
    only "FAIL" and "BAD" as wrong answers.
    """
    status: str = result["status"]
    if status == "TIMEOUT":
        return "TLIM"
    if status.startswith("ERROR"):
        return "ERR"
    if status.startswith(WRONG_STATUS):
        return "BAD"
    if status != PROVEN_STATUS:
        return "UNPR"
    if result["obj"] is None:
        return "ERR"
    if result["expected"] is None:
        return "-"
    return "OK" if abs(result["obj"] - result["expected"]) < 0.01 else "FAIL"


def report(result: dict[str, Any], expected: float | None) -> str:
    """One instance's result, as single-instance mode prints it and a log keeps it."""
    obj_str = f"{result['obj']:.6g}" if result["obj"] is not None else "N/A"
    time_str = f"{result['time']:.2f}s" if result["time"] is not None else "N/A"
    lines = [
        "",
        f"Instance: {result['instance']}",
        f"  PathWyse obj:    {obj_str}",
        f"  PathWyse time:   {time_str}",
        f"  PathWyse status: {result['status']}",
    ]
    if result.get("threads") is not None:
        lines.append(f"  PathWyse threads: {result['threads']}")
    if result["note"]:
        lines.append(f"  Note:            {result['note']}")
    if result["tour"]:
        tour_str = " -> ".join(str(n) for n in result["tour"][:10])
        if len(result["tour"]) > 10:
            tour_str += " -> ..."
        lines.append(f"  Tour ({len(result['tour'])} nodes): {tour_str}")
    if expected is not None:
        lines.append(f"  Expected:        {expected:.6g}")
        verdict = classify(result)
        if verdict == "OK":
            lines.append(f"  MATCH (diff={abs(result['obj'] - expected):.6f})")
        elif verdict == "FAIL":
            lines.append(f"  MISMATCH (diff={abs(result['obj'] - expected):.4f})")
        elif verdict == "BAD":
            lines.append("  WRONG ANSWER (its tour fails the check)")
        else:
            lines.append(f"  NOT COMPARED ({verdict}: not proven optimal)")
    return "\n".join(lines) + "\n"


LOG_OUTPUT = "--- PathWyse output ---"


def write_log(logs: Path, result: dict[str, Any]) -> None:
    """The run's report, then PathWyse's own output, gzipped without a name
    or time stamp as logs/<instance>.log.gz (multicap_table.py --check-logs)."""
    text = report(result, result["expected"]) + f"{LOG_OUTPUT}\n" + result.get("output", "")
    logs.mkdir(parents=True, exist_ok=True)
    log = logs / f"{result['instance']}.log.gz"
    temp = log.with_name(f".{log.name}.tmp")  # replaced whole: a stopped write keeps the old
    temp.write_bytes(gzip.compress(text.encode(), mtime=0))
    os.replace(temp, log)


def run_single(
    pw_bin: Path,
    instance_path: Path,
    expected: float | None,
    time_limit: int,
    verbose: bool,
    algo: str = "PWDefault",
) -> dict[str, Any]:
    """Run PathWyse on one instance, return result dict.

    An instance that cannot be converted gives an ERROR row, not an exception,
    so one bad file does not lose the rest of a batch.
    """
    tmpdir = Path(tempfile.mkdtemp(prefix="cptp_pw_"))
    note = ""
    scale = 1
    data = None
    threads = None
    try:
        pw_instance, scale, data = convert_instance(instance_path, tmpdir)
        unit_buckets = needs_unit_buckets(algo, data)
        notes = ["unit_size buckets"] if unit_buckets else []
        if data is not None:
            unlimited = len(data["edge_limits"]) - len(limited_edge_rows(data))
            if unlimited:
                notes.append(f"{unlimited} edge rows without a limit left out")
        settings_path = tmpdir / "pathwyse.set"
        if not write_settings(pw_bin, algo, settings_path, unit_buckets=unit_buckets):
            notes.append("no pathwyse.set: PathWyse defaults")
        note = "; ".join(notes)
        threads = pathwyse_threads(settings_path)
        result = run_pathwyse(
            pw_bin, pw_instance, time_limit=time_limit, algo=algo, settings_path=settings_path
        )
    except (OSError, ValueError, AssertionError, IndexError, KeyError, OverflowError) as e:
        result = _no_result(f"ERROR: {e}")
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    # Unscale the objective
    if result["obj"] is not None and scale != 1:
        result["obj"] = result["obj"] / scale

    if data is not None:
        check_answer(result, data, scale)

    name = instance_path.stem
    result["instance"] = name
    result["set"] = instance_set(instance_path)
    result["note"] = note
    result["threads"] = threads

    if expected is None:
        expected = load_optimal_csv(instance_path)
    result["expected"] = expected

    if verbose:
        sys.stdout.write(report(result, expected))

    return result


CSV_HEADER = [
    "instance",
    "set",
    "algo",
    "obj",
    "time_s",
    "status",
    "timestamp",
    "machine",
    "pathwyse",
    "note",
]


def _is_data(line: str) -> bool:
    """True for a CSV line, header or row; False for a blank or comment line."""
    return bool(line.strip()) and not line.startswith("#")


def check_csv_header(csv_path: Path) -> None:
    """Exit (2), before anything runs, if csv_path has a header other than CSV_HEADER.

    benchmarks/pathwyse.csv (the paper's rows) has the older header without
    the algo and pathwyse columns, so new rows go to a file of their own.
    """
    if not csv_path.exists():
        return
    with open(csv_path) as check:
        for line in check:
            if _is_data(line):
                header = next(csv.reader([line]))
                if header != CSV_HEADER:
                    print(
                        f"Error: {csv_path} has columns {header}, expected {CSV_HEADER}; "
                        "write to another file",
                        file=sys.stderr,
                    )
                    sys.exit(2)
                return


def _kept_lines(csv_path: Path, replaced: set[tuple[str, str]]) -> tuple[list[str], list[str]]:
    """(comment lines above the header, lines below it) of csv_path, minus replaced rows.

    A row is replaced when its (instance, algo) is in replaced.
    """
    head: list[str] = []
    body: list[str] = []
    if not csv_path.exists():
        return head, body
    seen_header = False
    with open(csv_path, newline="") as f:
        for raw in f:
            line = raw if raw.endswith("\n") else raw + "\n"
            if not seen_header:
                seen_header = _is_data(line)
                if not seen_header:
                    head.append(line)
                continue
            if _is_data(line):
                fields = next(csv.reader([line]))
                if len(fields) > 2 and (fields[0], fields[2]) in replaced:
                    continue
            body.append(line)
    return head, body


def write_rows(csv_path: Path, rows: list[list[str]]) -> None:
    """Write rows (CSV_HEADER's columns) into csv_path, replacing earlier runs.

    A row replaces the file's rows of the same instance and algorithm; every
    other row, and every comment line, is kept as it was. The new file is
    written beside the old one and then moved over it, so a run that fails or
    is interrupted before this point, or while writing, leaves the existing
    rows untouched.
    """
    head, body = _kept_lines(csv_path, {(row[0], row[2]) for row in rows})
    tmp = csv_path.with_name(f".{csv_path.name}.{os.getpid()}.tmp")
    tmp.unlink(missing_ok=True)  # left by a killed run whose pid this one reuses
    try:
        with open(tmp, "x", newline="") as f:
            f.writelines(head)
            writer = csv.writer(f)
            writer.writerow(CSV_HEADER)
            f.writelines(body)
            writer.writerows(rows)
        if csv_path.exists():
            shutil.copymode(csv_path, tmp)
        os.replace(tmp, csv_path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def main() -> None:  # noqa: C901 - argument handling and the report loop
    parser = argparse.ArgumentParser(
        description="Run PathWyse on instance(s) and verify against known optimal values."
    )
    parser.add_argument("instance", help="Instance file or directory of instances")
    parser.add_argument(
        "--expected", type=float, help="Expected optimal value (overrides optimal.csv lookup)"
    )
    parser.add_argument("--pathwyse-bin", help="Path to PathWyse binary")
    parser.add_argument(
        "--time-limit",
        type=int,
        default=120,
        help="Time limit per instance in seconds (default: 120)",
    )
    parser.add_argument(
        "--algo",
        choices=sorted(ALGO_SETTINGS),
        default="PWDefault",
        help="PathWyse algorithm (default: PWDefault, with the checkout's pathwyse.set)",
    )
    parser.add_argument(
        "--csv",
        help="Write results to this CSV file, replacing its rows of the same instances "
        "and algorithm (other rows are kept)",
    )
    parser.add_argument("--machine", help="Machine description (e.g. 'AMD Ryzen 9 3950X 32T')")
    parser.add_argument(
        "--logs",
        metavar="DIR",
        help="Keep each run's report and PathWyse's output as DIR/<instance>.log.gz "
        "(with --csv, once its rows are written, so a stopped batch changes neither)",
    )
    parser.add_argument(
        "--require-pathwyse",
        metavar="COMMIT",
        help="Refuse to run unless the binary's provenance stamp proves it was built at "
        "COMMIT (run_pathwyse_reference.sh passes setup_pathwyse.sh's pin)",
    )
    args = parser.parse_args()

    # Every refusal before a run exits 2, so a caller can tell it from a mismatch (1).
    pw_bin = find_pathwyse_bin(args.pathwyse_bin)
    if not pw_bin.exists():
        print(f"Error: PathWyse binary not found at {pw_bin}", file=sys.stderr)
        print("Run ./benchmarks/setup_pathwyse.sh first", file=sys.stderr)
        sys.exit(2)

    if args.csv:
        check_csv_header(Path(args.csv))
    revision = pathwyse_revision(pw_bin)
    if args.require_pathwyse and revision != args.require_pathwyse:
        why = (
            "no provenance stamp proves which commit it was built at"
            if revision == UNKNOWN_REVISION
            else f"its provenance stamp proves it was built at {revision}"
        )
        print(
            f"Error: {pw_bin} is not the pinned PathWyse {args.require_pathwyse}: {why}. "
            "Run ./benchmarks/setup_pathwyse.sh",
            file=sys.stderr,
        )
        sys.exit(2)

    instances = find_instances(Path(args.instance))
    logs = Path(args.logs) if args.logs else None
    if logs is not None:
        try:
            logs.mkdir(parents=True, exist_ok=True)
        except OSError as e:
            print(f"Error: cannot use {logs} for logs: {e}", file=sys.stderr)
            sys.exit(2)

    # Table header for batch mode
    batch = len(instances) > 1
    if batch:
        print(
            f"Running PathWyse {args.algo} ({revision}) on {len(instances)} instances "
            f"(time limit: {args.time_limit}s)"
        )
        print(
            f"{'Instance':<30} {'PW Obj':>12} {'PW Time':>10} {'Threads':>7} "
            f"{'Expected':>12} {'Match':>7}"
        )
        print("-" * 81)

    results = []
    verdicts: Counter[str] = Counter()

    for inst_path in instances:
        # --expected is only meaningful for a single instance; a batch uses optimal.csv
        expected = None if batch else args.expected

        r = run_single(
            pw_bin, inst_path, expected, args.time_limit, verbose=not batch, algo=args.algo
        )
        results.append(r)
        if logs is not None and not args.csv:
            write_log(logs, r)  # with a CSV, after its rows: a stopped batch keeps both old
        verdict = classify(r)
        verdicts[verdict] += 1

        if batch:
            obj_str = f"{r['obj']:.6g}" if r["obj"] is not None else "N/A"
            time_str = f"{r['time']:.2f}s" if r["time"] is not None else "N/A"
            exp_str = f"{r['expected']:.6g}" if r["expected"] is not None else "N/A"
            thr_str = str(r["threads"]) if r["threads"] is not None else "N/A"
            print(
                f"{inst_path.stem:<30} {obj_str:>12} {time_str:>10} {thr_str:>7} "
                f"{exp_str:>12} {verdict:>7}"
            )

    if batch:
        print("-" * 81)
        print(
            f"{verdicts['OK']} match, {verdicts['FAIL']} mismatch, {verdicts['BAD']} wrong "
            f"tour, {verdicts['-']} solved without a known optimum, {verdicts['UNPR']} not "
            f"proven optimal, {verdicts['TLIM'] + verdicts['ERR']} timeout/error out of "
            f"{len(instances)}"
        )

    if args.csv:
        timestamp = datetime.now().astimezone().isoformat(timespec="seconds")
        machine = args.machine or ""
        write_rows(
            Path(args.csv), [csv_row(r, args.algo, timestamp, machine, revision) for r in results]
        )
        if logs is not None:
            for r in results:
                write_log(logs, r)

    if verdicts["FAIL"] + verdicts["BAD"] > 0:
        sys.exit(1)


def find_instances(target: Path) -> list[Path]:
    """The instance file, or a directory's .sppcc and .vrp files; exits (2) if none."""
    if target.is_dir():
        instances = sorted(target.glob("*.sppcc")) + sorted(target.glob("*.vrp"))
        if not instances:
            print(f"No .sppcc or .vrp files found in {target}", file=sys.stderr)
            sys.exit(2)
        return instances
    if target.is_file():
        return [target]
    print(f"Error: {target} not found", file=sys.stderr)
    sys.exit(2)


def csv_row(r: dict[str, Any], algo: str, timestamp: str, machine: str, revision: str) -> list[str]:
    """One result as a CSV_HEADER row; the note says how many threads PathWyse used."""
    threads = f"PathWyse threads: {r['threads']}" if r.get("threads") is not None else ""
    return [
        r["instance"],
        r["set"],
        algo,
        f"{r['obj']:.12g}" if r["obj"] is not None else "",
        f"{r['time']:.3f}" if r["time"] is not None else "",
        r["status"],
        timestamp,
        machine,
        revision,
        "; ".join(x for x in (r["note"], threads) if x),
    ]


if __name__ == "__main__":
    main()
