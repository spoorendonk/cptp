"""The drone data-collection converter (#245): benchmarks/convert_drone.py.

The tests here build their own small pickles. Those marked ``download`` are
opt-in, as they fetch the JCSS files (about 10 MB) and need highspy for the
independent MIP:

    CPTP_DRONE=1 uv run --with highspy pytest tests/python/test_drone.py
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import math
import os
import pickle
import subprocess
import sys
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import pytest
from cptp import Model, Status, load

if TYPE_CHECKING:
    from types import ModuleType

REPO_ROOT = Path(__file__).resolve().parents[2]
CONVERTER = REPO_ROOT / "benchmarks" / "convert_drone.py"
OPTS = [("time_limit", "60"), ("output_flag", "false")]

download = pytest.mark.skipif(
    os.environ.get("CPTP_DRONE") != "1", reason="downloads the JCSS files: set CPTP_DRONE=1"
)


@pytest.fixture(scope="module")
def cd() -> ModuleType:
    spec = importlib.util.spec_from_file_location("convert_drone", CONVERTER)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["convert_drone"] = module  # dataclasses looks its module up
    spec.loader.exec_module(module)
    return module


# Depot at (0, 0), sensors at (3, 0), (0, 4) and (3, 4) km; the file's flying
# energy is 200 J/m, its hovering energy 700/9 J per MB.
XY = [(0.0, 0.0), (3000.0, 0.0), (0.0, 4000.0), (3000.0, 4000.0)]
DATA_MB = [0, 900, 1000, 451]
REWARDS = [0, 3, 2, 7]


def _raw(hover_points: int = 0) -> list[Any]:
    """One instance as the original's generate_3D_points returns it."""
    n = len(XY) - 1
    m = n + 1 + hover_points
    pts = XY + [(1500.0, 2000.0)] * hover_points
    dist = np.array([[200.0 * math.dist(pts[i], pts[j]) for j in range(m)] for i in range(m)])
    sensors = [[XY[i], {i}] for i in range(1, n + 1)]
    hover = [[(1500.0, 2000.0), {1, 2}] for _ in range(hover_points)]
    weights = np.array(DATA_MB, dtype=np.int32)
    return [
        [[XY[0], {0}], *sensors, *hover],
        sensors,
        hover,
        np.array(REWARDS, dtype=np.int32),
        weights,
        dist,
        weights / 9 * 700,
    ]


def test_unpickler_refuses_other_globals(cd: ModuleType, tmp_path: Path) -> None:
    marker = tmp_path / "ran"

    class Payload:
        def __reduce__(self) -> tuple[Any, tuple[str]]:
            return (os.system, (f"touch {marker}",))

    with pytest.raises(pickle.UnpicklingError, match="refused global"):
        cd.unpickle(pickle.dumps(Payload()))
    assert not marker.exists()


def test_unpickler_replaces_sympy_objects(cd: ModuleType) -> None:
    # sympy.Point2D(1, 2), as protocol 0 writes a reduce call: nothing of
    # sympy is imported or run, the object is inert.
    obj = cd.unpickle(b"csympy.geometry.point\nPoint2D\n(I1\nI2\ntR.")
    assert isinstance(obj, cd.Inert)
    assert obj.args == (1, 2)


def test_parses_numpy_pickle(cd: ModuleType) -> None:
    raw = [_raw()] * cd.INSTANCES_PER_FILE
    insts = cd.parse_file(3, pickle.dumps(raw, protocol=4))
    assert len(insts) == cd.INSTANCES_PER_FILE
    assert insts[0].rewards == REWARDS
    assert insts[0].data_mb == DATA_MB
    assert insts[0].flying_j[1][3] == pytest.approx(200 * 4000)


@pytest.mark.parametrize(
    ("part", "value", "message"),
    [
        (5, np.array([[0.0, 1.0], [2.0, 0.0]]), "shape"),
        (3, np.array([0.0, 1.0, 2.0, 3.0]), "integers"),
        (4, np.array([5, 1, 1, 1], dtype=np.int32), "depot"),
        (6, -np.ones(4), "negative"),
    ],
)
def test_rejects_inconsistent_instance(cd: ModuleType, part: int, value: Any, message: str) -> None:
    raw = _raw()
    raw[part] = value
    with pytest.raises(ValueError, match=message):
        cd.parse_instance(3, raw, "test")


def test_rejects_asymmetric_distances(cd: ModuleType) -> None:
    raw = _raw()
    raw[5] = raw[5].copy()
    raw[5][1, 2] += 1.0
    with pytest.raises(ValueError, match="symmetric"):
        cd.parse_instance(3, raw, "test")


def test_converted_file_loads_and_solves(cd: ModuleType, tmp_path: Path) -> None:
    insts = {3: [cd.parse_instance(3, _raw(), "a"), cd.parse_instance(3, _raw(2), "b")]}
    files = cd.convert(insts, "2.5", "2")
    assert files == cd.convert(insts, "2.5", "2")  # the same every time
    assert set(files) == {
        "E2.5-S2/jcss-n3-01.vrp",
        "E2.5-S2/jcss-n3-02.vrp",
        "E2.5-S2/manifest.csv",
    }

    rows = list(csv.DictReader(files["E2.5-S2/manifest.csv"].decode().splitlines()))
    assert [(r["kind"], r["hover_points_dropped"]) for r in rows] == [
        ("exact", "0"),
        ("restricted", "2"),
    ]
    for r in rows:
        data = files[f"E2.5-S2/{r['file']}"]
        assert r["sha256"] == hashlib.sha256(data).hexdigest()
        assert (r["n"], r["energy_J"], r["storage_MB"]) == ("3", "2500000", "2000")

    path = tmp_path / "jcss-n3-01.vrp"
    path.write_bytes(files["E2.5-S2/jcss-n3-01.vrp"])
    prob = load(str(path))
    # Edges {1,2} {1,3} {1,4} {2,3} {2,4} {3,4}: 3, 4, 5, 5, 4, 3 km.
    np.testing.assert_array_equal(prob.edge_costs, np.zeros(6))
    np.testing.assert_array_equal(
        prob.edge_amounts, [[600000, 800000, 1000000, 1000000, 800000, 600000]]
    )
    # 700/9 J per MB, rounded up: 900 MB is 70000 J exactly, 1000 MB 77777.8 J,
    # 451 MB 35077.8 J.
    np.testing.assert_array_equal(prob.edge_node_amounts, [[0, 70000, 77778, 35078]])
    np.testing.assert_array_equal(prob.edge_limits, [2500000])
    np.testing.assert_array_equal(prob.profits, REWARDS)
    np.testing.assert_array_equal(prob.capacities, [2000])
    np.testing.assert_array_equal(prob.demands, DATA_MB)

    # Each pair flies 12 km, 2.4 MJ, and hovers over 0.1 MJ: only one sensor
    # fits the energy, and sensor 3 (reward 7) is the best. Sensors 1 and 3
    # (1351 MB, reward 10) would fit the data.
    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)
    assert result.status == Status.Optimal
    assert result.objective == pytest.approx(-7)


# The original's limits, in the units of its files (JCSS inputs.py: E in J,
# S in MB), by the article's E in MJ and S in GB.
ORIGINAL_E_J = {"2.5": 2_500_000, "5": 5_000_000, "10": 10_000_000}
ORIGINAL_S_MB = {"2": 2000, "4": 4000, "8": 8000, "16": 16000}


def _compact_mip(highspy: Any, raw: list[Any], energy_j: int, storage_mb: int) -> int:
    """The largest reward of one pickled instance with no hover points.

    A compact MTZ model, written apart from the converter: arcs y_ij, visits
    z_i, Miller-Tucker-Zemlin orders u_i; 0 -> i -> 0 is a tour, and so is
    none. It reads the pickle's own arrays, as the original's ILP.py does:
    rewards, data sizes (MB), the distance matrix (J, inputs.py's distance
    times 200 J/m) and the hovering energy (J), all floats as stored.
    """
    _, sensors, hover, rewards, data_mb, flying_j, hovering_j = raw
    assert hover == []
    n = len(sensors)
    nodes = range(n + 1)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    y = {(i, j): h.addBinary() for i in nodes for j in nodes if i != j}
    z = [h.addBinary() for _ in nodes]
    u = {i: h.addVariable(lb=1, ub=n) for i in range(1, n + 1)}
    for i in range(1, n + 1):
        h.addConstr(sum(y[i, j] for j in nodes if j != i) == z[i])
        h.addConstr(sum(y[j, i] for j in nodes if j != i) == z[i])
        for j in range(1, n + 1):
            if j != i:
                h.addConstr(u[j] >= u[i] + 1 - n * (1 - y[i, j]))
    h.addConstr(sum(y[0, j] for j in range(1, n + 1)) <= 1)
    flying = sum(float(flying_j[i, j]) * y[i, j] for i, j in y)
    hovering = sum(float(hovering_j[i]) * z[i] for i in range(1, n + 1))
    h.addConstr(flying + hovering <= energy_j)
    h.addConstr(sum(int(data_mb[i]) * z[i] for i in range(1, n + 1)) <= storage_mb)
    h.maximize(sum(int(rewards[i]) * z[i] for i in range(1, n + 1)))
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    reward: float = h.getInfo().objective_function_value
    return round(reward)


@pytest.fixture(scope="module")
def n10(cd: ModuleType) -> bytes:
    data: bytes = cd.download(10)
    return data


@download
@pytest.mark.parametrize("energy", ["2.5", "5", "10"])
@pytest.mark.parametrize("storage", ["2", "4", "8", "16"])
def test_n10_optimum_matches_compact_mip(
    cd: ModuleType, n10: bytes, tmp_path: Path, energy: str, storage: str
) -> None:
    highspy = pytest.importorskip("highspy")
    insts = cd.parse_file(10, n10)
    raws = cd.unpickle(n10)  # the restricted unpickler: never pickle.load it
    files = cd.convert({10: insts}, energy, storage)
    for k, (inst, raw) in enumerate(zip(insts, raws, strict=True), start=1):
        assert inst.exact
        path = tmp_path / f"jcss-n10-{k:02d}.vrp"
        path.write_bytes(files[f"E{energy}-S{storage}/{path.name}"])
        model = Model()
        model.set_problem(load(str(path)))
        result = model.solve(OPTS)
        assert result.status == Status.Optimal
        want = _compact_mip(highspy, raw, ORIGINAL_E_J[energy], ORIGINAL_S_MB[storage])
        assert -result.objective == pytest.approx(want), path.name


@download
def test_cli_writes_every_instance_the_same_each_run(tmp_path: Path) -> None:
    outs = [tmp_path / "a", tmp_path / "b"]
    for out in outs:
        args = ["--energy", "5", "--storage", "4", "--out", str(out)]
        result = subprocess.run(
            [sys.executable, str(CONVERTER), *args],
            capture_output=True,
            text=True,
            timeout=600,
            check=False,
        )
        assert result.returncode == 0, result.stderr
    written = [sorted(p.relative_to(out) for p in out.rglob("*") if p.is_file()) for out in outs]
    assert written[0] == written[1]
    assert len(written[0]) == 8 * 13 + 1
    for rel in written[0]:
        assert (outs[0] / rel).read_bytes() == (outs[1] / rel).read_bytes(), rel

    rows = list(csv.DictReader((outs[0] / "E5-S4" / "manifest.csv").read_text().splitlines()))
    assert len(rows) == 8 * 13
    ns = dict.fromkeys(r["n"] for r in rows)
    # The instances with no hover point, per n: those of n = 10, 15, 20, 50,
    # 100 and 200 as #245 counted them.
    exact = {int(n): sum(r["kind"] == "exact" for r in rows if r["n"] == n) for n in ns}
    assert exact == {10: 13, 15: 13, 20: 13, 25: 12, 50: 8, 100: 5, 150: 1, 200: 0}
    for r in rows:
        assert (r["kind"] == "exact") == (r["hover_points_dropped"] == "0")
        prob = load(str(outs[0] / "E5-S4" / r["file"]))
        assert prob.num_edge_rows == 1
        assert prob.num_nodes == int(r["n"]) + 1
