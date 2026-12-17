#!/usr/bin/env python3
"""Solve the drone survey instances and report which rows bind (#246).

``run`` solves each instance of ``gen_survey.py``'s set with cptp under a time
limit, one thread each, ``--jobs`` at a time, and appends one row per instance
to ``--csv`` as it finishes; a second run skips the instances already there.
Per instance: status, objective, bound, gap, sites visited, each row's use
and limit, and peak RSS.

``table`` prints, per setting, the share solved to optimality, the mean sites
visited and how often the rows bind, over all instances and over the optimal
ones only. The areas **cost** on an instance when its objective is worse than
that of the instance without areas of the same base (n, layout, tour length,
travel cost): then some exposure row binds at every optimum. A row is
**tight** at a solution when the solution uses it and its slack is at most
``TIGHT`` of its limit, or when, used or not, some insertion of one unvisited
site, at any leg, raises the row and every such insertion goes over the
limit. Tight tests one row against one-site insertions, so it misses rows
that bind only together with another row or against larger changes, and
counts rows whose blocked insertions would not pay anyway; the areas cost is
the measure of exposure binding. The solutions are the best
found within the time limit, on a machine that may be loaded, so another run
may find others: the CSV's first line says so.

Usage::

    uv run python benchmarks/survey_table.py run [--jobs 5] [--time-limit 30]
    uv run python benchmarks/survey_table.py table [--csv benchmarks/survey.csv]
"""

from __future__ import annotations

import argparse
import csv
import io
import multiprocessing
import re
import resource
import sys
from collections import defaultdict
from pathlib import Path
from typing import TYPE_CHECKING

import cptp
import numpy as np

if TYPE_CHECKING:
    from collections.abc import Iterable

    from numpy.typing import NDArray

REPO = Path(__file__).resolve().parent.parent
INSTANCES = REPO / "benchmarks" / "instances" / "survey"
SETTINGS = REPO / "benchmarks" / "instances" / "survey-smoke" / "settings.csv"
CSV_OUT = REPO / "benchmarks" / "survey.csv"

NOTE = (
    "# gen_survey.py's set, solved by benchmarks/survey_table.py run: the best"
    " solution within a time limit, one thread, one or more runs at a time on a machine"
    " that may be loaded; another run may find other solutions (#246)"
)
FIELDS = [
    "file",
    "status",
    "objective",
    "bound",
    "gap",
    "seconds",
    "time_limit",
    "sites",
    "energy_used",
    "energy_limit",
    "storage_used",
    "storage_limit",
    "exposure_used",
    "exposure_limits",
    "battery_binds",
    "storage_binds",
    "exposure_binds",
    "peak_rss_mb",
]


TIGHT = 0.05


def tight(rises: NDArray[np.float64], used: float, limit: float) -> bool:
    """Used with a small slack, or, used or not, the slack fits none of the insertions
    that raise the row (some do): a row with limit 0, a no-fly zone, is tight that way."""
    slack = limit - used
    up = rises[rises > 0]
    return (used > 0 and slack <= TIGHT * limit) or (bool(up.size) and not np.any(up <= slack))


def binding(
    problem: cptp.Problem, tour: list[int], used: list[float], limits: list[float]
) -> tuple[bool, list[bool]]:
    """Whether storage and each edge row are tight at the tour (``tight``)."""
    n = problem.num_nodes
    edges = problem.graph_edges()
    dense = np.zeros((problem.num_edge_rows, n, n))
    dense[:, edges[:, 0], edges[:, 1]] = problem.edge_amounts
    dense[:, edges[:, 1], edges[:, 0]] = problem.edge_amounts
    nodes = problem.edge_node_amounts
    closed = [*tour, tour[0]] if len(tour) > 1 else [tour[0], tour[0]]
    a, b = np.array(closed[:-1]), np.array(closed[1:])
    out = np.array(sorted(set(range(n)) - set(tour)), dtype=np.int64)
    # rise[r, i, k]: row r's increase when site out[i] goes between a[k] and b[k]
    rise = (
        dense[:, a[None, :], out[:, None]]
        + dense[:, out[:, None], b[None, :]]
        - dense[:, a, b][:, None, :]
        + nodes[:, out][:, :, None]
    )
    rows = [tight(rise[r], used[r], limits[r]) for r in range(len(used))]
    demand = problem.demand_rows[0]
    stored = float(demand[np.array(tour)].sum())
    storage = tight(demand[out], stored, problem.capacity)
    return storage, rows


def solve_one(task: tuple[Path, str, float]) -> dict[str, str]:
    """Solve one instance in this (fresh) process; return its CSV row."""
    directory, rel, time_limit = task
    problem = cptp.load(str(directory / rel))
    model = cptp.Model()
    model.set_problem(problem)
    opts = [("time_limit", str(time_limit)), ("threads", "1"), ("output_flag", "false")]
    result = model.solve(opts)
    tour = [int(v) for v in result.tour] or [problem.source]
    if len(tour) > 1 and tour[0] == tour[-1]:
        tour = tour[:-1]
    sites = sorted(set(tour) - {problem.source})
    index = {(min(a, b), max(a, b)): e for e, (a, b) in enumerate(problem.graph_edges())}
    closed = zip(tour, tour[1:] + tour[:1], strict=True)
    legs = [index[min(a, b), max(a, b)] for a, b in closed] if len(tour) > 1 else []
    amounts = problem.edge_amounts
    node_amounts = problem.edge_node_amounts
    used = [
        float(sum(amounts[r][e] for e in legs) + sum(node_amounts[r][i] for i in set(tour)))
        for r in range(problem.num_edge_rows)
    ]
    limits = [float(v) for v in problem.edge_limits]
    storage = float(sum(problem.demand_rows[0][i] for i in sites))
    storage_binds, rows_bind = binding(problem, tour, used, limits)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_mb = rss / 2**20 if sys.platform == "darwin" else rss / 2**10
    return {
        "file": rel,
        "status": result.status.name,
        "objective": f"{result.objective:.0f}",
        "bound": f"{result.bound:.0f}",
        "gap": f"{result.gap:.6f}",
        "seconds": f"{result.time_seconds:.1f}",
        "time_limit": f"{time_limit:g}",
        "sites": str(len(sites)),
        "energy_used": f"{used[0]:.0f}",
        "energy_limit": f"{limits[0]:.0f}",
        "storage_used": f"{storage:.0f}",
        "storage_limit": f"{problem.capacity:.0f}",
        "exposure_used": " ".join(f"{u:.0f}" for u in used[1:]),
        "exposure_limits": " ".join(f"{c:.0f}" for c in limits[1:]),
        "battery_binds": str(int(rows_bind[0])),
        "storage_binds": str(int(storage_binds)),
        "exposure_binds": " ".join(str(int(v)) for v in rows_bind[1:]),
        "peak_rss_mb": f"{rss_mb:.0f}",
    }


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    lines = [s for s in path.read_text().splitlines() if not s.startswith("#")]
    return list(csv.DictReader(io.StringIO("\n".join(lines))))


def read_settings(path: Path = SETTINGS) -> dict[str, dict[str, str]]:
    with path.open() as f:
        return {row["file"]: row for row in csv.DictReader(f)}


def run(args: argparse.Namespace) -> int:
    settings = read_settings()
    done = {row["file"] for row in read_csv(args.csv)}
    pattern = re.compile(args.filter)
    todo = [rel for rel in settings if pattern.search(rel) and rel not in done]
    if not args.csv.is_file():
        with args.csv.open("w", newline="") as f:
            f.write(NOTE + "\n")
            csv.DictWriter(f, FIELDS).writeheader()
    print(f"{len(todo)} to solve, {len(done)} already in {args.csv}", flush=True)
    tasks = [(args.instances, rel, args.time_limit) for rel in todo]
    # A fresh process per instance: its peak RSS is that instance's alone.
    with multiprocessing.Pool(args.jobs, maxtasksperchild=1) as pool:
        for k, row in enumerate(pool.imap_unordered(solve_one, tasks), start=1):
            with args.csv.open("a", newline="") as f:
                csv.DictWriter(f, FIELDS).writerow(row)
            print(f"[{k}/{len(todo)}] {row['file']} {row['status']} gap {row['gap']}", flush=True)
    return 0


# --- the table ---


def setting_of(s: dict[str, str]) -> str:
    k = int(s["areas"])
    return f"{k}" if k <= 1 else f"{k} {s['overlap']} {s['series']}"


def exposure_binding(row: dict[str, str]) -> int:
    return sum(int(v) for v in row["exposure_binds"].split())


def pct(part: int, whole: int) -> str:
    return "-" if whole == 0 else f"{100 * part / whole:.0f}"


def mean(values: list[int]) -> str:
    return "-" if not values else f"{sum(values) / len(values):.1f}"


def without_areas(rel: str) -> str:
    """The file of the instance without areas of the same base."""
    return re.sub(r"-a\d+(-[a-z]+-[a-z]+)?-c", "-a0-c", rel)


def costs(rows: list[dict[str, str]]) -> None:
    """Set ``cost`` (and ``cost_opt``, both optimal) per row with areas: 1, 0 or empty."""
    by_file = {r["file"]: r for r in rows}
    for r in rows:
        base = by_file.get(without_areas(r["file"]))
        r["cost"] = r["cost_opt"] = ""
        if not r["exposure_limits"] or base is None:
            continue
        # cptp minimizes (profit is negative cost): areas cost when the objective is higher.
        worse = str(int(float(r["objective"]) > float(base["objective"]) + 0.5))
        r["cost"] = worse
        if r["status"] == base["status"] == "Optimal":
            r["cost_opt"] = worse


def summarize(rows: list[dict[str, str]]) -> list[str]:
    """The cells after the setting: over all instances, then optimal only."""
    opt = [r for r in rows if r["status"] == "Optimal"]
    cells = [str(len(rows)), pct(len(opt), len(rows))]
    for group, key in ((rows, "cost"), (opt, "cost_opt")):
        n = len(group)
        has_areas = [r for r in group if r["exposure_limits"]]
        compared = [r for r in has_areas if r[key]]
        cells += [
            mean([int(r["sites"]) for r in group]),
            pct(sum(r["battery_binds"] == "1" for r in group), n),
            pct(sum(r["storage_binds"] == "1" for r in group), n),
            pct(sum(r[key] == "1" for r in compared), len(compared)),
            mean([exposure_binding(r) for r in has_areas]),
        ]
    return cells


HEADER = (
    "| {key} | inst | opt % | sites | battery % | storage % | areas cost % | exp. tight "
    "| sites (opt) | battery % (opt) | storage % (opt) | areas cost % (opt) | exp. tight (opt) |"
)


def table(rows: Iterable[dict[str, str]], key: str, label: str) -> str:
    groups: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        groups[r[key]].append(r)
    out = [HEADER.format(key=label), "|" + " --- |" * 13]
    out += [f"| {g} | " + " | ".join(summarize(groups[g])) + " |" for g in groups]
    return "\n".join(out)


def report(args: argparse.Namespace) -> int:
    settings = read_settings()
    rows = []
    for r in read_csv(args.csv):
        s = settings[r["file"]]
        rows.append(
            {
                **r,
                "setting": setting_of(s),
                "size": f"n{s['n']} {s['layout']}",
                "length": f"t{s['tour']} cost {s['cost']}",
            }
        )
    order = {rel: j for j, rel in enumerate(settings)}
    rows.sort(key=lambda r: order[r["file"]])
    costs(rows)
    print(
        "battery %, storage %: instances where that row is tight; areas cost %: instances"
        " with areas whose objective is worse than without them (some exposure row binds);"
        " exp. tight: the mean number of exposure rows tight. Tight is a test of one row"
        " against one-site insertions, so it misses rows that bind only together with"
        " another row or against larger changes, and counts rows whose blocked insertions"
        " would not pay anyway: it errs both ways, and areas cost is the measure of"
        " exposure binding. Over all instances, the columns describe"
        " the best solutions found, and areas cost compares those: for time-limited ones it"
        " says little; the (opt) columns hold optimal instances, their areas cost an optimum"
        " with areas against the optimum without."
    )
    for key, label in (("setting", "areas"), ("size", "sites"), ("length", "tour length")):
        print()
        print(table(rows, key, label))
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="solve the instances, appending to --csv")
    r.add_argument("--instances", type=Path, default=INSTANCES)
    r.add_argument("--csv", type=Path, default=CSV_OUT)
    r.add_argument("--jobs", type=int, default=5)
    r.add_argument("--time-limit", type=float, default=30.0)
    r.add_argument("--filter", default="", help="solve only the files this regex finds")
    t = sub.add_parser("table", help="print the tables from --csv")
    t.add_argument("--csv", type=Path, default=CSV_OUT)
    args = ap.parse_args(argv)
    return run(args) if args.cmd == "run" else report(args)


if __name__ == "__main__":
    sys.exit(main())
