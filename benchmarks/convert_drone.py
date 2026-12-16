#!/usr/bin/env python3
"""Convert the public drone data-collection instances to cptp's TSPLIB format.

Issue #245 (part of #241). Betti Sorbelli, Navarra, Palazzetti, Pinotti and
Prencipe, "Wireless IoT sensors data collection reward maximization by
leveraging multiple energy- and storage-constrained UAVs", JCSS 2024,
doi:10.1016/j.jcss.2023.103475, plan drones that collect sensor data under an
energy and a storage limit. Their instances are in
https://github.com/TheAnswer96/JCSS, ``problems/exaustive_test/``: one pickle
per n = 10, 15, 20, 25, 50, 100, 150, 200 sensors, 13 instances each.

That repository states no licence: this script downloads the files at the
pinned ``COMMIT``, checks their SHA-256 and writes the converted instances
outside version control (``benchmarks/instances/drone/`` is ignored by git).

With one drone, each converted instance is a profitable tour:

* the depot is node 1, sensor i is node i + 1;
* profit: the sensor's reward; the travel costs nothing (``TRAVEL_COST_SCALE : 0``);
* energy, one edge row: ``EDGE_LIMIT : E`` in joules; each edge's amount is the
  file's flying energy for that leg (``EDGE_WEIGHT_SECTION``, ``1 SCALE 1``),
  each node's amount the file's hovering energy for its sensor
  (``NODE_AMOUNT_SECTION``);
* data, one capacity row: ``CAPACITY : S`` in MB, each sensor's data in MB
  (``DEMAND_SECTION``).

Everything is taken from the files: the distance matrix (flying energy,
200 J/m) and the hovering energy (700 J/s over 9 MB/s) as stored; nothing is
recomputed from coordinates. The units are those of the original's inputs.py,
which writes the files: the matrix is the distance times ``ALFA = 200`` J/m,
the hovering energy the data size over ``GAMMA = 9`` MB/s times ``BETA = 700``
J/s, and its limits are ``E = [2500000, 5000000, 10000000]`` J and
``S = [2000, 4000, 8000, 16000]`` MB, as its ILP.py compares them.

**Rounding** (once, here, so that every solver reads the same integers): every
energy amount is rounded up to a whole joule. Rewards, data sizes, E and S are
integers already. Rounding up keeps the triangle inequality, and any tour
within the converted limits is within the original's, so the converted
optimum never exceeds the original's; it is lower only where a tour fits the
original within the rounding, under one joule per leg and sensor out of
millions.

**Hover points.** The original also lets the drone hover where the ranges of
two or more sensors meet and collect from all of them at once. The converter
keeps the depot and the sensors' own points only. An instance whose file has no
such point is ``exact``: the same problem as the original's. One with any is
``restricted``: those points are dropped, so its optimum is a lower bound on
the original's (the manifest gives their number).

Outputs, for each E and S given, under ``--out`` (default
``benchmarks/instances/drone/``): ``E<E>-S<S>/jcss-n<n>-<k>.vrp`` for
k = 01..13, and ``E<E>-S<S>/manifest.csv`` with each file's n, instance, E,
S, kind, number of hover points dropped and SHA-256. E is in MJ and S in GB, as
in the article: E in {2.5, 5, 10}, S in {2, 4, 8, 16}. The output is the same
on every run.

The files are Python pickles. They are read with a restricted unpickler that
builds numpy arrays and replaces every sympy object (the waypoints'
coordinates, which the conversion does not use) by an inert one; any other
class in a file is an error. Never ``pickle.load`` a downloaded file.

Usage: ``python benchmarks/convert_drone.py --energy 2.5 --storage 2 [--out DIR]``;
both options take several values, and every pair is written.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import math
import pickle
import sys
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

try:  # numpy >= 2
    from numpy._core.multiarray import _reconstruct
except ImportError:  # pragma: no cover - numpy 1
    from numpy.core.multiarray import _reconstruct

COMMIT = "18579d70be34491de57d5e03e43cce12858cb380"
URL = f"https://raw.githubusercontent.com/TheAnswer96/JCSS/{COMMIT}/problems/exaustive_test"

# n -> SHA-256 of problem_n<n>_t0_h20.dat at COMMIT
FILES = {
    10: "4a3a910fb0bd9fef0975f570b7c1dc697a7019652e444436c3b1d39f62c0cd60",
    15: "566d1f9a59b14f4d8ecef4063820631d6df91f3d55a7e7c03cc8e756015b9ad9",
    20: "f9bd6730c88f588c60b260fe34418e931b53c0a423b1d61f4b9149ac547abe8c",
    25: "8c29766419f870d44c72d7a72992209dc7be14c81941b460fce21d202f269233",
    50: "30ffe959177077862e1f16d88e1b010d98a56aeba90c1b67bd81e18fbb94dbbd",
    100: "f34a69533ed9c57b085e5fd7bafc89737d04baa497f68238996866e63c2b3ee2",
    150: "21586b3bde5e8e6d0b1a350d5361f8fac07f1ac3157b0c2998c0fa3f7769b7c8",
    200: "1ae41c8cf7b5c293117e67a57c9c76ac474b6aea928f3b1483a0a3b50da0b695",
}
INSTANCES_PER_FILE = 13

# The article's limits: E in MJ, S in GB; the files count joules and MB.
ENERGY_MJ = ("2.5", "5", "10")
STORAGE_GB = ("2", "4", "8", "16")
JOULES_PER_MJ = 1_000_000
MB_PER_GB = 1000

REPO = Path(__file__).resolve().parent.parent
DEFAULT_OUT = REPO / "benchmarks" / "instances" / "drone"


def file_name(n: int) -> str:
    return f"problem_n{n}_t0_h20.dat"


# --- reading the pickles ---


class Inert:
    """Stands in for every sympy object: keeps its arguments, runs nothing."""

    def __init__(self, *args: object, **kwargs: object) -> None:
        self.args = args

    def __setstate__(self, state: object) -> None:
        self.state = state


# (module, name) -> what the unpickler builds for it.
ALLOWED: dict[tuple[str, str], Any] = {
    ("numpy.core.multiarray", "_reconstruct"): _reconstruct,
    ("numpy._core.multiarray", "_reconstruct"): _reconstruct,
    ("numpy", "ndarray"): np.ndarray,
    ("numpy", "dtype"): np.dtype,
}


class RestrictedUnpickler(pickle.Unpickler):
    """Builds numpy arrays, replaces sympy objects by ``Inert``, refuses the rest."""

    def find_class(self, module: str, name: str, /) -> Any:
        if module == "sympy" or module.startswith("sympy."):
            return Inert
        if (module, name) in ALLOWED:
            return ALLOWED[(module, name)]
        raise pickle.UnpicklingError(f"refused global {module}.{name}")


def unpickle(data: bytes) -> Any:
    return RestrictedUnpickler(io.BytesIO(data)).load()


@dataclass
class Instance:
    """One instance of a file: the depot (index 0) and n sensors."""

    n: int
    rewards: list[int]  # per node, depot 0
    data_mb: list[int]  # per node, depot 0
    flying_j: list[list[float]]  # (n + 1) x (n + 1), the file's distance matrix
    hovering_j: list[float]  # per node, depot 0
    hover_points: int  # the intersection waypoints the conversion drops

    @property
    def exact(self) -> bool:
        return self.hover_points == 0


def _int_array(a: Any, length: int, what: str) -> list[int]:
    if not isinstance(a, np.ndarray) or a.shape != (length,) or a.dtype.kind not in "iu":
        raise ValueError(f"{what}: expected {length} integers")
    return [int(v) for v in a]


def _float_array(a: Any, shape: tuple[int, ...], what: str) -> np.ndarray[Any, Any]:
    if not isinstance(a, np.ndarray) or a.dtype.kind != "f" or a.shape != shape:
        raise ValueError(f"{what}: expected floats of shape {shape}")
    if not np.all(np.isfinite(a)) or np.any(a < 0):
        raise ValueError(f"{what}: a value is negative or not finite")
    return a


def parse_instance(n: int, raw: Any, what: str) -> Instance:
    """Check one pickled instance and keep the depot and sensor parts.

    ``raw`` is ``[waypoints, sensor points, intersection points, rewards,
    data sizes, distance matrix, hovering energy]``, as the original's
    ``inputs.generate_3D_points`` returns it; the waypoints are the depot, the
    n sensors and then the intersection points, in that order.
    """
    if not isinstance(raw, list) or len(raw) != 7:
        raise ValueError(f"{what}: expected a list of 7 parts")
    waypoints, sensors, hover, rewards, data_mb, dist, hovering = raw
    if not (isinstance(waypoints, list) and isinstance(sensors, list) and isinstance(hover, list)):
        raise ValueError(f"{what}: waypoints are not lists")
    if len(sensors) != n:
        raise ValueError(f"{what}: {len(sensors)} sensors, expected {n}")
    m = len(waypoints)
    if m != 1 + n + len(hover):
        raise ValueError(f"{what}: {m} waypoints, expected 1 + {n} + {len(hover)}")
    # Waypoint 0 covers the depot {0}, waypoint i the sensor {i} alone.
    for i, wp in enumerate(waypoints[: n + 1]):
        if not (isinstance(wp, list) and len(wp) == 2 and wp[1] == {i}):
            raise ValueError(f"{what}: waypoint {i} does not cover node {i} alone")
    rew = _int_array(rewards, n + 1, f"{what} rewards")
    mb = _int_array(data_mb, n + 1, f"{what} data sizes")
    sub = _float_array(dist, (m, m), f"{what} distances")[: n + 1, : n + 1]
    if not np.array_equal(sub, sub.T) or np.any(np.diag(sub) != 0):
        raise ValueError(f"{what}: distance matrix is not symmetric with a zero diagonal")
    hov = _float_array(hovering, (n + 1,), f"{what} hovering energy")
    if rew[0] != 0 or mb[0] != 0 or hov[0] != 0:
        raise ValueError(f"{what}: the depot has a reward, data or hovering energy")
    if any(v < 0 for v in rew) or any(v < 0 for v in mb):
        raise ValueError(f"{what}: a negative reward or data size")
    return Instance(
        n=n,
        rewards=rew,
        data_mb=mb,
        flying_j=[[float(v) for v in row] for row in sub],
        hovering_j=[float(v) for v in hov],
        hover_points=len(hover),
    )


def parse_file(n: int, data: bytes) -> list[Instance]:
    raw = unpickle(data)
    if not isinstance(raw, list) or len(raw) != INSTANCES_PER_FILE:
        raise ValueError(f"{file_name(n)}: expected a list of {INSTANCES_PER_FILE} instances")
    return [parse_instance(n, r, f"{file_name(n)} instance {k + 1}") for k, r in enumerate(raw)]


def download(n: int) -> bytes:
    with urllib.request.urlopen(f"{URL}/{file_name(n)}", timeout=60) as response:
        data: bytes = response.read()
    digest = hashlib.sha256(data).hexdigest()
    if digest != FILES[n]:
        raise ValueError(f"{file_name(n)}: SHA-256 {digest}, expected {FILES[n]}")
    return data


# --- writing ---


def joules(x: float) -> int:
    """The rounding rule: an energy amount, up to a whole joule."""
    return math.ceil(x)


def render(name: str, comment: str, inst: Instance, energy_j: int, storage_mb: int) -> str:
    dim = inst.n + 1
    out = [
        f"NAME : {name}",
        f"COMMENT : {comment}",
        f"DIMENSION : {dim}",
        "EDGE_WEIGHT_TYPE : EXPLICIT",
        "EDGE_WEIGHT_FORMAT : LOWER_ROW",
        f"CAPACITY : {storage_mb}",
        f"EDGE_LIMIT : {energy_j}",
        "TRAVEL_COST_SCALE : 0",
        "EDGE_WEIGHT_SECTION",
    ]
    out += [" ".join(str(joules(inst.flying_j[i][j])) for j in range(i)) for i in range(1, dim)]
    out.append("DEMAND_SECTION")
    out += [f"{i + 1} {inst.data_mb[i]}" for i in range(dim)]
    out.append("PROFIT_SECTION")
    out += [f"{i + 1} {inst.rewards[i]}" for i in range(dim)]
    out += ["EDGE_RESOURCE_SECTION", "1 SCALE 1", "NODE_AMOUNT_SECTION"]
    out += [f"{i + 1} {joules(inst.hovering_j[i])}" for i in range(dim)]
    out += ["DEPOT_SECTION", "1", "-1", "EOF"]
    return "\n".join(out) + "\n"


def set_dir(energy: str, storage: str) -> str:
    return f"E{energy}-S{storage}"


def convert(instances: dict[int, list[Instance]], energy: str, storage: str) -> dict[str, bytes]:
    """Return {path relative to --out: bytes} for one E and S, manifest included."""
    energy_j = round(float(energy) * JOULES_PER_MJ)
    storage_mb = int(storage) * MB_PER_GB
    sub = set_dir(energy, storage)
    files: dict[str, bytes] = {}
    rows = ["file,n,instance,energy_J,storage_MB,kind,hover_points_dropped,sha256"]
    for n, insts in sorted(instances.items()):
        for k, inst in enumerate(insts, start=1):
            base = f"jcss-n{n}-{k:02d}"
            kind = "exact" if inst.exact else "restricted"
            comment = (
                f"JCSS 2024 (Betti Sorbelli et al.), TheAnswer96/JCSS@{COMMIT[:12]} "
                f"problems/exaustive_test/{file_name(n)} instance {k} of "
                f"{INSTANCES_PER_FILE}; E {energy} MJ, S {storage} GB; {kind}"
            )
            data = render(f"{base}-{sub}", comment, inst, energy_j, storage_mb).encode()
            files[f"{sub}/{base}.vrp"] = data
            digest = hashlib.sha256(data).hexdigest()
            rows.append(
                f"{base}.vrp,{n},{k},{energy_j},{storage_mb},{kind},{inst.hover_points},{digest}"
            )
    files[f"{sub}/manifest.csv"] = ("\n".join(rows) + "\n").encode()
    return files


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--energy", nargs="+", required=True, choices=ENERGY_MJ, help="E in MJ")
    ap.add_argument("--storage", nargs="+", required=True, choices=STORAGE_GB, help="S in GB")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args(argv)
    instances = {n: parse_file(n, download(n)) for n in FILES}
    written = 0
    for energy in dict.fromkeys(args.energy):
        for storage in dict.fromkeys(args.storage):
            for rel, data in convert(instances, energy, storage).items():
                p = args.out / rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_bytes(data)
                written += 1
    print(f"wrote {written} files to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
