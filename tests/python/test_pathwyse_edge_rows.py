"""compare_pathwyse.py with edge resource rows (#247).

The format tests import the script; the agreement test runs the real PathWyse
binary (benchmarks/setup_pathwyse.sh, or $PATHWYSE_BIN) and is skipped
without one. A stub binary stands in where only the checking is tested.
"""

import itertools
import math
import os
import random
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest
from cptp import Model, Status, load

REPO_ROOT = Path(__file__).resolve().parents[2]
BENCH = REPO_ROOT / "benchmarks"
sys.path.insert(0, str(BENCH))
import compare_pathwyse  # noqa: E402

COMPARE = BENCH / "compare_pathwyse.py"
OPTS = [("time_limit", "30"), ("output_flag", "false")]

# The tiny SPPRCLIB-style instance of test_pathwyse_bench.py, no edge rows.
NO_EDGE_ROWS = """NAME : tiny
TYPE : SPPRC
DIMENSION : 3
CAPACITY : 10
EDGE_WEIGHT_SECTION
0 1 1
1 0 1
1 1 0
NODE_WEIGHT_SECTION
0 -21 -24
DEMAND_SECTION
1 0
2 1
3 1
DEPOT_SECTION
1
-1
EOF
"""

# What compare_pathwyse.py wrote for it before edge rows (HEAD 151c41d).
NO_EDGE_ROWS_PW = """NAME : tiny
COMMENT : \nSIZE : 3
DIRECTED : 1
CYCLIC : 1
ORIGIN : 0
DESTINATION : 0
RESOURCES : 1
RES_NAMES : 0
RES_TYPE
0 CAP
END
RES_BOUND
0 0 10
END
EDGE_COST
0 0 0
0 1 1
0 2 1
1 0 1
1 1 0
1 2 1
2 0 1
2 1 1
2 2 0
END
NODE_COST
0 0
1 -21
2 -24
END
NODE_CONSUMPTION
0 0 0
0 1 1
0 2 1
END
"""

# A 3 x 4 rectangle (EUC_2D distances 3 4 5 5 4 3 on edges {1,2} {1,3} {1,4}
# {2,3} {2,4} {3,4}): row 1 is a battery, flying (the distance) and hovering
# (node amounts, the depot's 1 included); row 2 lists one edge; row 3 has no limit.
EDGE_ROWS = """NAME : rect
DIMENSION : 4
CAPACITY : 7
EDGE_LIMIT : 12 4 1e17
TRAVEL_COST_SCALE : 2
NODE_COORD_SECTION
1 0 0
2 3 0
3 0 4
4 3 4
DEMAND_SECTION
1 0
2 1
3 1
4 1
PROFIT_SECTION
1 0
2 5
3 6
4 10
EDGE_RESOURCE_SECTION
1 SCALE 1
2 1 4 3
3 SCALE 0
NODE_AMOUNT_SECTION
1 1 0 0
2 2 0 0
3 1 1 0
4 0 1 0
EOF
"""


def convert(tmp_path: Path, text: str, name: str = "inst.vrp") -> tuple[dict[str, Any], str]:
    src = tmp_path / name
    src.write_text(text)
    data = compare_pathwyse.parse_tsplib(src)
    out = tmp_path / "inst.pw"
    compare_pathwyse.convert_to_pathwyse(data, out)
    return data, out.read_text()


def block(pw: str, name: str) -> list[str]:
    """The lines of a PathWyse file's block NAME .. END."""
    lines = pw.splitlines()
    start = lines.index(name) + 1
    return lines[start : lines.index("END", start)]


def test_without_edge_rows_the_file_is_as_before(tmp_path: Path) -> None:
    _, pw = convert(tmp_path, NO_EDGE_ROWS, "tiny.sppcc")
    assert pw == NO_EDGE_ROWS_PW


def test_edge_row_with_node_amounts_is_one_time_resource(tmp_path: Path) -> None:
    data, pw = convert(tmp_path, EDGE_ROWS)
    assert "RESOURCES : 3" in pw  # the capacity row and the two limited edge rows
    assert block(pw, "RES_TYPE") == ["0 CAP", "1 TIME", "2 TIME"]
    # The depot's node amount is on every tour: it comes off the limit (12 - 1)
    assert block(pw, "RES_BOUND") == ["0 0 7", "1 0 11", "2 0 4"]
    node = block(pw, "NODE_CONSUMPTION")
    assert node[4:] == ["1 0 0", "1 1 2", "1 2 1", "1 3 0", "2 0 0", "2 1 0", "2 2 1", "2 3 1"]
    edge = block(pw, "EDGE_CONSUMPTION")
    assert len(edge) == 2 * 4 * 3  # both directions of each edge, per row
    assert {"1 0 1 3", "1 1 0 3", "1 0 3 5", "1 2 3 3", "2 0 3 3", "2 3 0 3", "2 0 1 0"} <= set(
        edge
    )
    # The travel cost is twice the distance; SCALE amounts are of the distance
    assert "0 3 10" in block(pw, "EDGE_COST")
    assert data["edge_amounts"][0][0][3] == 5.0


def test_fractional_edge_amount_is_refused(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="negative limit or amount 2.5 in edge row 2"):
        convert(tmp_path, EDGE_ROWS.replace("2 1 4 3", "2 1 4 2.5"))


def test_a_fractional_amount_of_an_unlimited_row_is_not_written(tmp_path: Path) -> None:
    _, pw = convert(tmp_path, EDGE_ROWS.replace("3 SCALE 0", "3 SCALE 0.5"))
    assert block(pw, "RES_TYPE") == ["0 CAP", "1 TIME", "2 TIME"]


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (("2 1 4 3", "4 1 4 3"), "bad or repeated row"),
        (("2 1 4 3", "2 1 1 3"), "bad or repeated edge"),
        (("3 SCALE 0\n", ""), "no line for row 3"),
        (("4 0 1 0\n", ""), "NODE_AMOUNT_SECTION has 3 lines"),
        (("EDGE_LIMIT : 12 4 1e17\n", ""), "EDGE_RESOURCE_SECTION without EDGE_LIMIT"),
        (("EDGE_LIMIT", "COST_LIMIT"), "COST_LIMIT is not supported"),
        (("1 1 0 0\n", "1 1 5 0\n"), "depot's amount 5.0 is over the limit 4.0 of edge row 2"),
    ],
)
def test_malformed_edge_rows_are_refused(
    tmp_path: Path, change: tuple[str, str], message: str
) -> None:
    with pytest.raises(ValueError, match=message):
        convert(tmp_path, EDGE_ROWS.replace(*change))


@pytest.mark.parametrize(
    ("tour", "wrong"),
    [
        ([0, 2, 4], ""),  # 0 -> 2 -> 0 (node 4 is PathWyse's depot copy): row 1 uses 10
        ([0, 3, 4], "edge row 2: amount 7 > 4"),  # row 1 uses 5 + 5 + 1, which fits
        ([0, 1, 3, 4], "edge row 1: amount 15 > 12"),  # 3 + 4 + 5, hovering 1 + 2
        ([0, 1, 1, 4], "tour [0, 1, 1, 4] visits a node twice"),
        ([0, 2, 1], "tour [0, 2, 1] does not run from the depot to the depot"),
    ],
)
def test_check_tour_holds_every_row(tmp_path: Path, tour: list[int], wrong: str) -> None:
    data, _ = convert(tmp_path, EDGE_ROWS)
    assert compare_pathwyse.check_tour(data, tour, 10.0) == wrong


def test_check_tour_compares_the_objective(tmp_path: Path) -> None:
    data, _ = convert(tmp_path, EDGE_ROWS)
    assert compare_pathwyse.check_tour(data, [0, 2, 4], 10.0) == ""
    assert compare_pathwyse.check_tour(data, [0, 2, 4], 9.0) == "tour costs 10, PathWyse says 9"


def stub_checkout(tmp_path: Path, output: str) -> dict[str, str]:
    """A PathWyse checkout whose binary prints output; the environment that runs it."""
    root = tmp_path / "pathwyse"
    (root / "bin").mkdir(parents=True)
    binary = root / "bin" / "pathwyse"
    binary.write_text(f"#!/bin/sh\ncat {tmp_path / 'out.txt'}\n")
    binary.chmod(0o755)
    (tmp_path / "out.txt").write_text(output)
    (root / "pathwyse.set").write_text("")
    return {**os.environ, "PATHWYSE_BIN": str(binary)}


def compare(target: Path, env: dict[str, str], *args: str) -> subprocess.CompletedProcess[str]:
    cmd = [sys.executable, str(COMPARE), str(target), "--time-limit", "5", *args]
    return subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=120, check=False)


def test_a_tour_that_breaks_an_edge_row_is_a_wrong_answer(tmp_path: Path) -> None:
    """Exit 1 and a WRONG status, also when the objective is the expected one."""
    inst = tmp_path / "rect.vrp"
    inst.write_text(EDGE_ROWS)
    # 0 -> 3 -> 0 costs 2 x 10 - 10, as said, but uses 7 of row 2's 4
    output = "Obj : 10\nTour : 0 3 4\nSolution Status : Optimal\nPWDefault Time : 0.1\n"
    out = tmp_path / "rows.csv"
    proc = compare(inst, stub_checkout(tmp_path, output), "--expected", "10", "--csv", str(out))
    assert proc.returncode == 1, proc.stdout + proc.stderr
    assert "WRONG ANSWER" in proc.stdout
    assert "PathWyse status: WRONG: Optimal, edge row 2: amount 7 > 4\n" in proc.stdout
    assert "1 edge rows without a limit left out; PathWyse threads: 1" in out.read_text()


@pytest.mark.parametrize("status", ["Super optimal", "NG-route"])
def test_a_relaxation_tour_is_unproven_not_wrong(tmp_path: Path, status: str) -> None:
    """A relaxation's tour may visit a node twice: no check, exit 0, unproven."""
    inst = tmp_path / "rect.vrp"
    inst.write_text(EDGE_ROWS)
    output = f"Obj : 4\nTour : 0 3 3 4\nSolution Status : {status}\nPWDefault Time : 0.1\n"
    proc = compare(inst, stub_checkout(tmp_path, output), "--expected", "10")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert f"PathWyse status: {status}\n" in proc.stdout
    assert "NOT COMPARED" in proc.stdout


@pytest.mark.parametrize(("algo", "threads"), [("PWDefault", 1), ("PWBucket", 2)])
def test_report_says_how_many_threads(tmp_path: Path, algo: str, threads: int) -> None:
    """The stub checkout's pathwyse.set is empty: PWDefault runs on PathWyse's defaults."""
    inst = tmp_path / "tiny.sppcc"
    inst.write_text(NO_EDGE_ROWS)
    output = f"Obj : -42\nTour : 0 1 2 3\nSolution Status : Optimal\n{algo} Time : 0.1\n"
    out = tmp_path / "rows.csv"
    env = stub_checkout(tmp_path, output)
    proc = compare(inst, env, "--algo", algo, "--expected", "-42", "--csv", str(out))
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert f"PathWyse threads: {threads}\n" in proc.stdout
    assert out.read_text().rstrip().endswith(f"PathWyse threads: {threads}")


# --- agreement with brute force, on the real PathWyse ---


def real_pathwyse() -> bool:
    """A PathWyse binary where compare_pathwyse.py looks: $PATHWYSE_BIN or the setup's."""
    return compare_pathwyse.find_pathwyse_bin(None).is_file()


def random_instance(seed: int, edge_rows: int, cap_rows: int) -> str:
    """Seven nodes, integer data; coordinates or a LOWER_ROW matrix by seed.

    Row 1 is SCALE 1 with node amounts (the depot's too), row 2 lists edges,
    row 3 is SCALE 2; each limit is about half of what a tour of all nodes
    uses, and each capacity half of the total demand, so that rows bind.
    """
    rng = random.Random(seed)
    n = 7
    xy = [(rng.randint(0, 20), rng.randint(0, 20)) for _ in range(n)]
    dist = [[int(math.dist(a, b) + 0.5) for b in xy] for a in xy]
    profit = [0] + [rng.randint(5, 30) for _ in range(n - 1)]
    demand = [[0] * cap_rows] + [[rng.randint(1, 5) for _ in range(cap_rows)] for _ in range(n - 1)]
    listed = {
        (i, j): rng.randint(1, 9) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.4
    }
    node_amount = [[rng.randint(0, 3) for _ in range(edge_rows)] for _ in range(n)]
    loop = [*range(n), 0]
    used = []
    for r in range(edge_rows):
        on_edges = 0
        for i, j in itertools.pairwise(loop):
            a, b = min(i, j), max(i, j)
            on_edges += (dist[a][b], listed.get((a, b), 0), 2 * dist[a][b])[r]
        used.append(on_edges + sum(row[r] for row in node_amount))
    limits = [max(1, u // 2) for u in used]
    caps = [max(1, sum(d[k] for d in demand) // 2) for k in range(cap_rows)]
    lines = [f"NAME : rand{seed}", f"DIMENSION : {n}", f"CAPACITY : {' '.join(map(str, caps))}"]
    lines += [f"EDGE_LIMIT : {' '.join(map(str, limits))}", f"TRAVEL_COST_SCALE : {seed % 2}"]
    if seed % 3 == 0:
        lines += ["EDGE_WEIGHT_TYPE : EXPLICIT", "EDGE_WEIGHT_FORMAT : LOWER_ROW"]
        lines += ["EDGE_WEIGHT_SECTION"]
        lines += [" ".join(str(dist[i][j]) for j in range(i)) for i in range(1, n)]
    else:
        lines += ["NODE_COORD_SECTION"] + [f"{v + 1} {x} {y}" for v, (x, y) in enumerate(xy)]
    lines += ["DEMAND_SECTION"] + [f"{v + 1} {' '.join(map(str, d))}" for v, d in enumerate(demand)]
    lines += ["PROFIT_SECTION"] + [f"{v + 1} {p}" for v, p in enumerate(profit)]
    lines += ["EDGE_RESOURCE_SECTION", "1 SCALE 1"]
    if edge_rows >= 2:
        lines += [f"2 {i + 1} {j + 1} {a}" for (i, j), a in listed.items()] or ["2 SCALE 0"]
    if edge_rows >= 3:
        lines += ["3 SCALE 2"]
    lines += ["NODE_AMOUNT_SECTION"]
    lines += [f"{v + 1} {' '.join(map(str, a))}" for v, a in enumerate(node_amount)]
    lines += ["DEPOT_SECTION", "1", "-1", "EOF"]
    return "\n".join(lines) + "\n"


def brute_force(path: Path) -> float:
    """The best tour's objective, every elementary tour from node 0 tried.

    Read back with cptp.load, so the instance means what the C++ reader says.
    """
    prob = load(str(path))
    n, rows = prob.num_nodes, prob.num_edge_rows
    edge_amounts, node_amounts = prob.edge_amounts.tolist(), prob.edge_node_amounts.tolist()
    demands, capacities = prob.demand_rows.tolist(), prob.capacities.tolist()
    limits, profits = prob.edge_limits.tolist(), prob.profits.tolist()
    cost: dict[tuple[int, int], float] = {}
    amount: list[dict[tuple[int, int], float]] = [{} for _ in range(rows)]
    for e, (i, j) in enumerate(prob.graph_edges().tolist()):
        cost[i, j] = cost[j, i] = float(prob.edge_costs[e])
        for r in range(rows):
            amount[r][i, j] = amount[r][j, i] = edge_amounts[r][e]
    best = math.inf
    for k in range(1, n):
        for visit in itertools.permutations(range(1, n), k):
            on_tour = [0, *visit]
            arcs = list(itertools.pairwise([*on_tour, 0]))
            if any(
                sum(demands[c][v] for v in on_tour) > capacities[c] + 1e-9
                for c in range(len(capacities))
            ):
                continue
            if any(
                sum(amount[r][a] for a in arcs) + sum(node_amounts[r][v] for v in on_tour)
                > limits[r] + 1e-9
                for r in range(rows)
            ):
                continue
            obj = sum(cost[a] for a in arcs) - sum(profits[v] for v in on_tour)
            best = min(best, obj)
    return best


CASES = [(seed, e, c) for e in (1, 2, 3) for c in (1, 2) for seed in (e * 10 + c, e * 10 + c + 5)]


@pytest.mark.skipif(not real_pathwyse(), reason="no PathWyse: run benchmarks/setup_pathwyse.sh")
@pytest.mark.parametrize(("seed", "edge_rows", "cap_rows"), CASES)
def test_pathwyse_agrees_with_brute_force(
    tmp_path: Path, seed: int, edge_rows: int, cap_rows: int
) -> None:
    inst = tmp_path / f"rand{seed}.vrp"
    inst.write_text(random_instance(seed, edge_rows, cap_rows))
    best = brute_force(inst)
    assert best < 0  # PathWyse is not asked for the depot-only tour
    model = Model()
    model.set_problem(load(str(inst)))
    result = model.solve(OPTS)
    assert result.status == Status.Optimal
    assert result.objective == pytest.approx(best)
    env = {k: v for k, v in os.environ.items() if not k.startswith("PW_STUB_")}
    proc = compare(inst, env, "--expected", str(best))
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "PathWyse status: Optimal\n" in proc.stdout
    assert "  MATCH" in proc.stdout
