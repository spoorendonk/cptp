"""Test the Python CPTP solver bindings."""

import locale
import os
import re
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from cptp import Model, Problem, SeparatorStats, Status, load, solve

DATA_DIR = Path(__file__).parent.parent / "data"
# ctest's python_tests names the binary of the build under test.
BIN_PATH = Path(
    os.environ.get("CPTP_SOLVE", Path(__file__).resolve().parents[2] / "build" / "cptp-solve")
)
# A child interpreter keeps `-S` when this one has it: ctest's python_tests
# runs without site so the venv's editable install cannot shadow the package.
PYTHON = [sys.executable, *(["-S"] if sys.flags.no_site else [])]
OPTS = [("time_limit", "30"), ("output_flag", "false")]


# ---------- Model.set_graph() API ----------


def test_model_basic() -> None:
    """Tour with set_graph: 3 nodes, visits 2 profitable ones."""
    model = Model()
    edges = np.array([[0, 1], [1, 0], [0, 2], [2, 0], [1, 2], [2, 1]], dtype=np.int32)
    costs = np.array([5.0, 5.0, 3.0, 3.0, 4.0, 4.0])

    model.set_graph(3, edges, costs)
    model.set_depot(0)
    model.set_profits(np.array([0.0, 10.0, 8.0]))
    model.add_capacity_resource(np.array([0.0, 2.0, 3.0]), 5.0)

    result = model.solve(OPTS)
    assert result.has_solution()
    assert result.is_optimal()
    assert result.status == Status.Optimal
    assert result.objective <= 0.0


def test_model_thread_count_change_between_solves() -> None:
    """Solves in one process with different thread counts all run (#141)."""
    model = Model()
    edges = np.array([[0, 1], [1, 0], [0, 2], [2, 0], [1, 2], [2, 1]], dtype=np.int32)
    model.set_graph(3, edges, np.array([5.0, 5.0, 3.0, 3.0, 4.0, 4.0]))
    model.set_depot(0)
    model.set_profits(np.array([0.0, 10.0, 8.0]))
    model.add_capacity_resource(np.array([0.0, 2.0, 3.0]), 5.0)

    for threads in ("1", "2", "1"):
        result = model.solve([*OPTS, ("threads", threads)])
        assert result.status == Status.Optimal, f"threads={threads}"


def test_model_negative_costs() -> None:
    """Tour with negative edge costs."""
    model = Model()
    edges = np.array([[0, 1], [1, 0], [0, 2], [2, 0], [1, 2], [2, 1]], dtype=np.int32)
    costs = np.array([-2.0, 5.0, 3.0, 3.0, 4.0, -1.0])

    model.set_graph(3, edges, costs)
    model.set_depot(0)
    model.set_profits(np.array([0.0, 5.0, 5.0]))
    model.add_capacity_resource(np.array([0.0, 1.0, 1.0]), 10.0)

    result = model.solve(OPTS)
    assert result.has_solution()
    assert result.objective < 0.0


def test_model_st_path() -> None:
    """s-t path mode via set_source/set_target."""
    model = Model()
    edges = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]], dtype=np.int32)
    costs = np.array([10.0, 8.0, 12.0, 6.0, 7.0, 5.0])

    model.set_graph(4, edges, costs)
    model.set_source(0)
    model.set_target(3)
    model.set_profits(np.array([0.0, 20.0, 15.0, 0.0]))
    model.add_capacity_resource(np.array([0.0, 3.0, 4.0, 0.0]), 7.0)

    result = model.solve(OPTS)
    assert result.has_solution()
    assert result.tour[0] == 0
    assert result.tour[-1] == 3


# ---------- load() + set_problem() ----------


def test_load_numeric_tour() -> None:
    """Load numeric tour instance and solve via set_problem."""
    prob = load(str(DATA_DIR / "tiny4.txt"))
    assert prob.num_nodes == 4
    assert prob.num_edges == 6
    assert prob.is_tour
    assert prob.source == prob.target

    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)
    assert result.is_optimal()
    assert result.objective == pytest.approx(-11.0)


def test_load_numeric_path() -> None:
    """Load numeric s-t path instance and solve."""
    prob = load(str(DATA_DIR / "tiny4_path.txt"))
    assert not prob.is_tour
    assert prob.source != prob.target

    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)
    assert result.has_solution()
    assert result.tour[0] == prob.source
    assert result.tour[-1] == prob.target


def test_load_tsplib() -> None:
    """Load TSPLIB .vrp instance."""
    prob = load(str(DATA_DIR / "tiny3.vrp"))
    assert prob.num_nodes > 0
    assert prob.is_tour

    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)
    assert result.has_solution()


def test_load_tsplib_edge_rows(tmp_path: Path) -> None:
    """cptp.load reads EDGE_LIMIT, EDGE_RESOURCE_SECTION and NODE_AMOUNT_SECTION (#243)."""
    # A 3 x 4 rectangle: EUC_2D distances 3 4 5 5 4 3 on edges {1,2} {1,3}
    # {1,4} {2,3} {2,4} {3,4}.
    path = tmp_path / "edge_rows.vrp"
    path.write_text(
        "NAME : edge_rows\nDIMENSION : 4\nCAPACITY : 7\n"
        "EDGE_LIMIT : 10 4\nTRAVEL_COST_SCALE : 0.5\n"
        "NODE_COORD_SECTION\n1 0 0\n2 3 0\n3 0 4\n4 3 4\n"
        "DEMAND_SECTION\n1 0\n2 1\n3 1\n4 1\n"
        "PROFIT_SECTION\n1 0\n2 5\n3 6\n4 10\n"
        "EDGE_RESOURCE_SECTION\n1 SCALE 1\n2 1 4 2.5\n"
        "NODE_AMOUNT_SECTION\n1 0 0\n2 0 1\n3 0 1\n4 0 1\nEOF\n"
    )
    prob = load(str(path))
    assert prob.num_edge_rows == 2
    np.testing.assert_array_equal(prob.edge_limits, [10.0, 4.0])
    np.testing.assert_array_equal(prob.edge_costs, [1.5, 2.0, 2.5, 2.5, 2.0, 1.5])
    np.testing.assert_array_equal(
        prob.edge_amounts, [[3.0, 4.0, 5.0, 5.0, 4.0, 3.0], [0.0, 0.0, 2.5, 0.0, 0.0, 0.0]]
    )
    np.testing.assert_array_equal(prob.edge_node_amounts, [[0, 0, 0, 0], [0, 1, 1, 1]])

    # Row 1 allows distance 10: one customer. Node 4 alone (cost 5, profit 10)
    # breaks row 2 (2 x 2.5 + 1 > 4), so node 2 or 3 alone: 3 - 5 = 4 - 6 = -2.
    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)
    assert result.status == Status.Optimal
    assert result.objective == pytest.approx(-2.0)


def test_load_oplib_cost_limit(tmp_path: Path) -> None:
    """OPLib's COST_LIMIT and NODE_SCORE_SECTION load without CAPACITY (#243)."""
    path = tmp_path / "op.oplib"
    path.write_text(
        "NAME : op\nTYPE : OP\nDIMENSION : 4\nCOST_LIMIT : 14\nEDGE_WEIGHT_TYPE : EUC_2D\n"
        "NODE_COORD_SECTION\n1 0 0\n2 3 0\n3 0 4\n4 3 4\n"
        "NODE_SCORE_SECTION\n1 0\n2 5\n3 6\n4 10\nDEPOT_SECTION\n 1\n -1\nEOF\n"
    )
    prob = load(str(path))
    assert prob.num_edge_rows == 1
    np.testing.assert_array_equal(prob.edge_costs, np.zeros(6))
    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)
    assert result.status == Status.Optimal
    assert result.objective == pytest.approx(-21.0)


# ---------- Problem class ----------


def test_problem_numpy_accessors() -> None:
    """Problem vector accessors return numpy arrays (zero-copy views)."""
    prob = load(str(DATA_DIR / "tiny4.txt"))

    assert isinstance(prob.edge_costs, np.ndarray)
    assert prob.edge_costs.dtype == np.float64
    assert len(prob.edge_costs) == prob.num_edges

    assert isinstance(prob.profits, np.ndarray)
    assert prob.profits.dtype == np.float64
    assert len(prob.profits) == prob.num_nodes

    assert isinstance(prob.demands, np.ndarray)
    assert prob.demands.dtype == np.float64
    assert len(prob.demands) == prob.num_nodes

    edges = prob.graph_edges()
    assert isinstance(edges, np.ndarray)
    assert edges.dtype == np.int32
    assert edges.shape == (prob.num_edges, 2)


def test_problem_constructor() -> None:
    """Build a Problem from Python and round-trip through the solver."""
    edges = np.array([[0, 1], [0, 2], [1, 2]], dtype=np.int32)
    costs = np.array([5.0, 3.0, 4.0])
    profits = np.array([0.0, 10.0, 8.0])
    demands = np.array([0.0, 2.0, 3.0])

    prob = Problem(
        num_nodes=3,
        edges=edges,
        edge_costs=costs,
        profits=profits,
        demands=demands,
        capacity=5.0,
        source=0,
        target=0,
        name="test",
    )
    assert prob.num_nodes == 3
    assert prob.num_edges == 3
    assert prob.is_tour
    assert prob.name == "test"
    np.testing.assert_array_equal(prob.edge_costs, costs)
    np.testing.assert_array_equal(prob.profits, profits)

    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)
    assert result.has_solution()


# ---------- SolveResult numpy + stats ----------


def test_result_numpy_tour() -> None:
    """SolveResult.tour is a numpy int32 array."""
    prob = load(str(DATA_DIR / "tiny4.txt"))
    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)

    assert isinstance(result.tour, np.ndarray)
    assert result.tour.dtype == np.int32
    assert len(result.tour) > 0

    assert isinstance(result.tour_arcs, np.ndarray)
    assert result.tour_arcs.dtype == np.int32


def test_result_stats() -> None:
    """SolveResult exposes cut statistics."""
    prob = load(str(DATA_DIR / "tiny4.txt"))
    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)

    assert isinstance(result.total_cuts, int)
    assert isinstance(result.separation_rounds, int)
    assert isinstance(result.nodes, int)
    assert result.time_seconds >= 0.0
    assert result.gap >= 0.0
    assert isinstance(result.separator_stats, dict)
    for name, stats in result.separator_stats.items():
        assert isinstance(name, str)
        assert isinstance(stats, SeparatorStats)
        assert stats.cuts_added >= 0
        assert stats.rounds_called >= 0
        assert stats.time_seconds >= 0.0


def test_status_enum() -> None:
    """Status enum values are accessible and distinct (an alias would drop out)."""
    assert [s.name for s in Status] == [
        "Optimal",
        "Feasible",
        "Infeasible",
        "Unbounded",
        "TimeLimit",
        "Error",
    ]


# ---------- solve() convenience wrapper ----------


def test_solve_wrapper_tour() -> None:
    """High-level solve() function for a tour."""
    edges = np.array([[0, 1], [1, 0], [0, 2], [2, 0], [1, 2], [2, 1]], dtype=np.int32)
    result = solve(
        num_nodes=3,
        edges=edges,
        edge_costs=np.array([5.0, 5.0, 3.0, 3.0, 4.0, 4.0]),
        profits=np.array([0.0, 10.0, 8.0]),
        demands=np.array([0.0, 2.0, 3.0]),
        capacity=5.0,
        depot=0,
        time_limit=30.0,
        verbose=False,
    )
    assert result.has_solution()
    assert isinstance(result.tour, np.ndarray)


def test_solve_wrapper_path() -> None:
    """High-level solve() with source != target."""
    edges = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]], dtype=np.int32)
    result = solve(
        num_nodes=4,
        edges=edges,
        edge_costs=np.array([10.0, 8.0, 12.0, 6.0, 7.0, 5.0]),
        profits=np.array([0.0, 20.0, 15.0, 0.0]),
        demands=np.array([0.0, 3.0, 4.0, 0.0]),
        capacity=7.0,
        source=0,
        target=3,
        time_limit=30.0,
    )
    assert result.has_solution()
    assert result.tour[0] == 0
    assert result.tour[-1] == 3


# ---------- Edge resource rows (#242) ----------

# tiny4, whose optimum is the tour 0-1-2-0 (-11) over edge 3, (1, 2). An edge
# row that forbids that edge leaves 0-1-3-0 at -1.
TINY4_EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]], dtype=np.int32)
TINY4_COSTS = np.array([10.0, 8.0, 12.0, 6.0, 7.0, 5.0])
TINY4_PROFITS = np.array([0.0, 20.0, 15.0, 10.0])
TINY4_DEMANDS = np.array([0.0, 3.0, 4.0, 2.0])
FORBID_12 = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])


def tiny4_model() -> Model:
    model = Model()
    model.set_graph(4, TINY4_EDGES, TINY4_COSTS)
    model.set_depot(0)
    model.set_profits(TINY4_PROFITS)
    model.add_capacity_resource(TINY4_DEMANDS, 7.0)
    return model


def test_model_edge_resource() -> None:
    """An edge row is enforced, and Problem shows it with its node amounts."""
    model = tiny4_model()
    model.add_edge_resource(FORBID_12, 0.0)
    result = model.solve(OPTS)
    assert result.is_optimal()
    assert result.objective == pytest.approx(-1.0)
    assert list(result.tour) == [0, 1, 3, 0]

    prob = model.problem()
    assert prob.num_edge_rows == 1
    np.testing.assert_array_equal(prob.edge_amounts, [FORBID_12])
    np.testing.assert_array_equal(prob.edge_node_amounts, np.zeros((1, 4)))
    np.testing.assert_array_equal(prob.edge_limits, [0.0])


def test_model_edge_resource_node_amounts() -> None:
    """Node amounts count in the row: a battery of 30 for flying and hovering."""
    model = tiny4_model()
    # 0-1-2-0 flies 24 and hovers 4 + 3 = 7 > 30 - 24; 0-1-3-0 flies 29 and
    # hovers 4 + 1; 0-1-0 flies 20 and hovers 4, at 20 - 20 = 0; 0-2-0 flies
    # 16 and hovers 3, at 16 - 15 = 1.
    model.add_edge_resource(TINY4_COSTS, 30.0, np.array([0.0, 4.0, 3.0, 1.0]))
    result = model.solve(OPTS)
    assert result.is_optimal()
    assert result.objective == pytest.approx(0.0)
    assert list(result.tour) == [0, 1, 0]
    np.testing.assert_array_equal(model.problem().edge_node_amounts, [[0.0, 4.0, 3.0, 1.0]])


def test_model_without_edge_rows_has_none() -> None:
    model = tiny4_model()
    assert model.solve(OPTS).objective == pytest.approx(-11.0)
    prob = model.problem()
    assert prob.num_edge_rows == 0
    assert prob.edge_amounts.shape == (0, 6)
    assert prob.edge_limits.shape == (0,)


def test_model_edge_resource_rejects_negative_amounts() -> None:
    """A negative amount is an error when the model is built."""
    model = tiny4_model()
    model.add_edge_resource(-FORBID_12, 0.0)
    with pytest.raises(ValueError, match="non-negative"):
        model.solve(OPTS)


def test_solve_wrapper_edge_rows() -> None:
    """solve() takes the R edge rows as arrays."""
    common = {
        "num_nodes": 4,
        "edges": TINY4_EDGES,
        "edge_costs": TINY4_COSTS,
        "profits": TINY4_PROFITS,
        "demands": TINY4_DEMANDS,
        "capacity": 7.0,
        "time_limit": 30.0,
        "verbose": False,
    }
    result = solve(**common, edge_amounts=np.array([FORBID_12]), edge_limits=[0.0])  # type: ignore[arg-type]
    assert result.objective == pytest.approx(-1.0)
    result = solve(
        **common,  # type: ignore[arg-type]
        edge_amounts=np.array([TINY4_COSTS, FORBID_12]),
        edge_limits=np.array([30.0, 1.0]),
        edge_node_amounts=np.array([[0.0, 4.0, 3.0, 1.0], [0.0, 0.0, 0.0, 0.0]]),
    )
    assert result.objective == pytest.approx(0.0)

    with pytest.raises(ValueError, match="needs edge_limits"):
        solve(**common, edge_amounts=np.array([FORBID_12]))  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="need edge_amounts"):
        solve(**common, edge_limits=[1.0])  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="one edge limit per row"):
        solve(**common, edge_amounts=np.array([FORBID_12]), edge_limits=[1.0, 2.0])  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="one row per edge row"):
        solve(
            **common,  # type: ignore[arg-type]
            edge_amounts=np.array([FORBID_12]),
            edge_limits=[1.0],
            edge_node_amounts=np.zeros((2, 4)),
        )
    with pytest.raises(ValueError, match="one row per edge row"):
        solve(
            **common,  # type: ignore[arg-type]
            edge_amounts=np.array([FORBID_12]),
            edge_limits=[1.0],
            edge_node_amounts=np.zeros((1, 0)),
        )


def test_model_edge_resource_rejects_empty_node_amounts() -> None:
    """An empty node-amount array is an error, not all 0 (None is)."""
    model = tiny4_model()
    with pytest.raises(ValueError, match="pass None"):
        model.add_edge_resource(FORBID_12, 0.0, np.array([]))


# ---------- CLI (__main__) ----------


def test_cli_tour() -> None:
    """python -m cptp on a tour instance."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(DATA_DIR / "tiny4.txt")],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0
    assert "Tour:" in result.stdout


@pytest.fixture
def no_capacity(tmp_path: Path) -> Path:
    """A .tsp file that is complete but for its CAPACITY (#203)."""
    path = tmp_path / "open.tsp"
    path.write_text(
        "NAME : open\nTYPE : TSP\nDIMENSION : 3\nEDGE_WEIGHT_TYPE : EUC_2D\n"
        "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\nEOF\n"
    )
    return path


def test_no_capacity_load_raises(no_capacity: Path) -> None:
    """cptp.load names the missing keyword."""
    with pytest.raises(RuntimeError, match="^TSPLIB: missing CAPACITY$"):
        load(str(no_capacity))


def test_no_capacity_cli_exits_1(no_capacity: Path) -> None:
    """python -m cptp names the missing keyword."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(no_capacity)], capture_output=True, text=True, timeout=60
    )
    assert result.returncode == 1
    assert result.stderr == "Error loading instance: TSPLIB: missing CAPACITY\n"
    assert result.stdout == ""


def test_no_capacity_binary_exits_1(no_capacity: Path) -> None:
    """cptp-solve names the missing keyword."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run(
        [str(BIN_PATH), str(no_capacity)], capture_output=True, text=True, timeout=60
    )
    assert result.returncode == 1
    assert "Error: TSPLIB: missing CAPACITY" in result.stderr
    assert "Tour:" not in result.stdout


@pytest.mark.parametrize("text", ["\u00a0", "\u00a0(id d)", "\u2013 x", "\u00e9"])
@pytest.mark.parametrize("name", ["C", "en_US.UTF-8"])
def test_section_line_with_text_is_locale_independent(tmp_path: Path, name: str, text: str) -> None:
    """Text after a section name is an error whatever the host's locale (#204)."""
    path = tmp_path / "text.vrp"
    path.write_text(
        "NAME : t\nDIMENSION : 3\nCAPACITY : 7\nNODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
        f"DEMAND_SECTION{text}\n1 0\n2 2\n3 1\nEOF\n",
        encoding="utf-8",
    )
    previous = locale.setlocale(locale.LC_CTYPE)
    try:
        locale.setlocale(locale.LC_CTYPE, name)
    except locale.Error:
        pytest.skip(f"locale {name} is not installed")
    try:
        with pytest.raises(RuntimeError, match="has text after its name"):
            load(str(path))
    finally:
        locale.setlocale(locale.LC_CTYPE, previous)


@pytest.mark.parametrize(
    "section",
    [
        " DEMAND_SECTION\n1 0\n2 2\n3 1\n",
        "DEMAND SECTION\n1 0\n2 2\n3 1\n",
        "DEMANDé_SECTION\n1 0\n2 2\n3 1\n",
        "NODE_WEIGHT_SECTION\n1： 0\n2： -5\n3： -4\n",
        "NODE_WEIGHT_SECTION\n0 -5 -4\n",
    ],
)
@pytest.mark.parametrize("name", ["C", "en_US.UTF-8"])
def test_unread_lines_are_locale_independent(tmp_path: Path, name: str, section: str) -> None:
    """A line that is not read is an error whatever the host's locale (#207)."""
    path = tmp_path / "unread.vrp"
    path.write_text(
        "NAME : t\nDIMENSION : 3\nCAPACITY : 7\nNODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
        f"DISPLAY_DATA_SECTION\n{section}EOF\n",
        encoding="utf-8",
    )
    previous = locale.setlocale(locale.LC_CTYPE)
    try:
        locale.setlocale(locale.LC_CTYPE, name)
    except locale.Error:
        pytest.skip(f"locale {name} is not installed")
    try:
        with pytest.raises(RuntimeError, match="^TSPLIB: line "):
            load(str(path))
    finally:
        locale.setlocale(locale.LC_CTYPE, previous)


@pytest.mark.parametrize(
    ("line", "quoted"),
    [(b"2 2 caf\xe9", r"2 2 caf\xe9"), (b"1\xa00", r"1\xa00"), ("2 2 é".encode(), "2 2 é")],
)
def test_error_quotes_bytes_that_are_not_utf8(tmp_path: Path, line: bytes, quoted: str) -> None:
    """An error quoting a line that is not UTF-8 is a RuntimeError still (#208)."""
    path = tmp_path / "latin1.vrp"
    path.write_bytes(
        b"NAME : t\nDIMENSION : 3\nCAPACITY : 7\nNODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
        b"DEMAND_SECTION\n" + line + b"\nEOF\n"
    )
    message = f'TSPLIB: line "{quoted}" is not a keyword or data'
    with pytest.raises(RuntimeError) as error:
        load(str(path))
    assert str(error.value) == message


@pytest.fixture
def named(tmp_path: Path) -> Callable[[bytes], Path]:
    """Writes a valid instance whose NAME is the given bytes (#208)."""

    def write(name: bytes) -> Path:
        path = tmp_path / "named.vrp"
        path.write_bytes(
            b"NAME : " + name + b"\nDIMENSION : 3\nCAPACITY : 7\n"
            b"NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
            b"DEMAND_SECTION\n1 0\n2 1\n3 1\nEOF\n"
        )
        return path

    return write


@pytest.mark.parametrize(
    ("raw", "name"), [(b"caf\xe9", r"caf\xe9"), ("café".encode(), "café"), (b"plain", "plain")]
)
def test_name_that_is_not_utf8(named: Callable[[bytes], Path], raw: bytes, name: str) -> None:
    """Problem.name escapes the bytes of a NAME that are not UTF-8 (#208)."""
    problem = load(str(named(raw)))
    assert problem.name == name
    problem.name = "café"
    assert problem.name == "café"


@pytest.mark.parametrize("extra", [[], ["--source", "0", "--target", "2"]])
def test_cli_name_that_is_not_utf8(named: Callable[[bytes], Path], extra: list[str]) -> None:
    """python -m cptp solves an instance whose NAME is not UTF-8 (#208)."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(named(b"caf\xe9")), *extra],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.startswith(r"Instance: caf\xe9 (3 nodes, ")


def test_cli_log_keeps_name_on_utf8_stdout(named: Callable[[bytes], Path]) -> None:
    """On a UTF-8 stdout, the log names the instance as it is, not escaped."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(named("café".encode()))],
        capture_output=True,
        timeout=60,
        env={**os.environ, "PYTHONIOENCODING": "utf-8"},
    )
    assert result.returncode == 0, result.stderr
    assert "Solving café tour problem with:" in result.stdout.decode("utf-8")


def test_cli_name_on_ascii_stdout(named: Callable[[bytes], Path]) -> None:
    """python -m cptp escapes the characters of a name stdout cannot encode (#211)."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(named("café".encode())), "--verbose"],
        capture_output=True,
        timeout=60,
        env={**os.environ, "PYTHONIOENCODING": "ascii"},
    )
    assert result.returncode == 0, result.stderr
    stdout = result.stdout.decode("ascii")
    assert r"Instance: caf\xe9 (3 nodes, " in stdout
    assert r"Solving caf\xe9 tour problem with:" in stdout


@pytest.mark.parametrize(
    ("encoding", "name", "printed"),
    [
        ("euc_kr", "\u3164", "\u3164".encode("euc_kr")),
        ("ascii:replace", "café", b"caf?"),
    ],
)
def test_cli_prints_name_stdout_encodes(
    named: Callable[[bytes], Path], encoding: str, name: str, printed: bytes
) -> None:
    """python -m cptp leaves a name alone that stdout can write (#211)."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(named(name.encode()))],
        capture_output=True,
        timeout=60,
        env={**os.environ, "PYTHONIOENCODING": encoding},
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.startswith(b"Instance: " + printed + b" (3 nodes, ")
    # The log, on by default, writes UTF-8 past stdout's encoding: it names the
    # instance escaped.
    escaped = name.encode("ascii", "backslashreplace")
    assert b"Solving " + escaped + b" tour problem with:" in result.stdout


def test_cli_log_escapes_name_that_is_not_utf8(named: Callable[[bytes], Path]) -> None:
    """python -m cptp --verbose logs a NAME that is not UTF-8 escaped (#211)."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(named(b"caf\xe9")), "--verbose"],
        capture_output=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr
    assert r"Solving caf\xe9 tour problem with:" in result.stdout.decode("utf-8")


@pytest.mark.parametrize("name", ["C", "en_US.UTF-8"])
def test_capacity_is_locale_independent(tmp_path: Path, name: str) -> None:
    """A Latin-1 no-break space ends the CAPACITY values in every locale (#206)."""
    path = tmp_path / "nbsp.vrp"
    path.write_bytes(
        b"NAME : t\nDIMENSION : 3\nCAPACITY : 100\xa0200\n"
        b"NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\nEOF\n"
    )
    previous = locale.setlocale(locale.LC_CTYPE)
    try:
        locale.setlocale(locale.LC_CTYPE, name)
    except locale.Error:
        pytest.skip(f"locale {name} is not installed")
    try:
        assert load(str(path)).num_capacities == 1
    finally:
        locale.setlocale(locale.LC_CTYPE, previous)


def test_cli_path_override() -> None:
    """python -m cptp with --source/--target override."""
    result = subprocess.run(
        [
            *PYTHON,
            "-m",
            "cptp",
            str(DATA_DIR / "tiny4.txt"),
            "--source",
            "0",
            "--target",
            "3",
        ],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0
    assert "Path:" in result.stdout


def test_cli_help() -> None:
    """python -m cptp --help prints its usage, defaults and exit status, exit 0."""
    # A wide COLUMNS, so that argparse's wrapping splits no phrase checked below.
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", "--help"],
        capture_output=True,
        text=True,
        timeout=60,
        env={**os.environ, "COLUMNS": "1000"},
    )
    assert result.returncode == 0
    assert "usage: cptp" in result.stdout
    # cptp-solve's defaults, not ones of its own (#215).
    assert "600" not in result.stdout
    assert "(default: none)" in result.stdout
    assert "(default: half the hardware threads, rounded up)" in result.stdout
    assert "Exit status" in result.stdout


def test_cli_logs_by_default() -> None:
    """python -m cptp shows the solver's log, as cptp-solve does, after its Instance line."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(DATA_DIR / "tiny4.txt")],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.startswith("Instance: "), result.stdout
    log = result.stdout.find(" tour problem with:")
    assert 0 < log < result.stdout.find("\nTour: "), result.stdout


@pytest.mark.parametrize(("verbose", "logged"), [(None, True), (True, True), (False, False)])
def test_solve_wrapper_logs_as_cptp_solve(
    capfd: pytest.CaptureFixture[str], verbose: bool | None, logged: bool
) -> None:
    """cptp.solve logs by default, as cptp-solve does; verbose=False hides the log (#215)."""
    edges = np.array([[0, 1], [0, 2], [1, 2]], dtype=np.int32)
    result = solve(
        num_nodes=3,
        edges=edges,
        edge_costs=np.array([5.0, 3.0, 4.0]),
        profits=np.array([0.0, 10.0, 8.0]),
        demands=np.array([0.0, 2.0, 3.0]),
        capacity=5.0,
        time_limit=30.0,
        verbose=verbose,
    )
    assert result.has_solution()
    assert ("Solving instance tour problem with:" in capfd.readouterr().out) == logged


def test_cli_version() -> None:
    """python -m cptp --version prints the package's version, exit 0, without an instance."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", "--version"], capture_output=True, text=True, timeout=60
    )
    assert result.returncode == 0, result.stderr
    assert re.fullmatch(r"cptp \S.*\n", result.stdout), result.stdout


@pytest.mark.parametrize(
    ("args", "message"),
    [
        ([str(DATA_DIR / "missing.txt")], "Error loading instance"),
        ([str(DATA_DIR / "tiny4.txt"), "stray"], "Unknown argument: stray"),
    ],
)
def test_cli_errors_exit_1(args: list[str], message: str) -> None:
    """python -m cptp exits 1 with the message on stderr."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", *args], capture_output=True, text=True, timeout=60
    )
    assert result.returncode == 1
    assert message in result.stderr
    assert "Tour:" not in result.stdout


# mip_max_nodes 0 stops HiGHS before its root LP, and with the warm start off
# nothing has found a tour by then: a limit before any solution (#194).
NO_INCUMBENT_OPTS = [("heu_ws", "false"), ("mip_max_nodes", "0"), ("threads", "1")]
NO_INCUMBENT_ARGS = [arg for key, value in NO_INCUMBENT_OPTS for arg in (f"--{key}", value)]


def test_limit_before_any_solution_has_none() -> None:
    """A limit before any incumbent keeps TimeLimit but has_solution() is False."""
    model = Model()
    model.set_problem(load(str(DATA_DIR / "tiny4.txt")))
    result = model.solve([*OPTS, *NO_INCUMBENT_OPTS])
    assert result.status == Status.TimeLimit
    assert not result.has_solution()
    assert len(result.tour) == 0


def test_cli_limit_before_any_solution_exits_1() -> None:
    """python -m cptp exits 1 and says no solution was found."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(DATA_DIR / "tiny4.txt"), *NO_INCUMBENT_ARGS],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 1, result.stdout
    assert "No feasible solution found (status: TimeLimit" in result.stdout
    assert "Tour:" not in result.stdout


def test_binary_limit_before_any_solution_exits_1() -> None:
    """cptp-solve prints a Tour line with no nodes and exits 1."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run(
        [
            str(BIN_PATH),
            str(DATA_DIR / "tiny4.txt"),
            *NO_INCUMBENT_ARGS,
            "--output_flag",
            "false",
        ],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 1, result.stdout
    assert "\nTour: \n" in result.stdout
    assert "Gap: inf%" in result.stdout


@pytest.mark.parametrize("args", [[], [str(DATA_DIR / "tiny4.txt"), "--threads", "two"]])
def test_cli_usage_errors_exit_2(args: list[str]) -> None:
    """python -m cptp exits 2 with argparse's usage on stderr."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", *args], capture_output=True, text=True, timeout=60
    )
    assert result.returncode == 2
    assert "usage: cptp" in result.stderr
    assert "Tour:" not in result.stdout


def test_cli_passes_options_to_the_solver() -> None:
    """python -m cptp hands an option it does not know to the solver."""
    result = subprocess.run(
        [*PYTHON, "-m", "cptp", str(DATA_DIR / "tiny4.txt"), "--verbose", "--rc_fixing", "off"],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stderr
    settings = [line for line in result.stdout.splitlines() if "Settings" in line]
    assert settings, result.stdout
    assert "rc_fixing=off" in settings[0]


def test_binary_help_on_stdout() -> None:
    """cptp-solve --help prints its usage, output and exit status to stdout, exit 0."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run([str(BIN_PATH), "--help"], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0
    assert result.stdout.startswith("cptp-solve")
    assert "Usage: " in result.stdout
    assert "\nOutput " in result.stdout
    assert "\nExit status:" in result.stdout
    assert result.stderr == ""


@pytest.mark.parametrize(
    ("args", "message"),
    [
        ([], "Usage: "),
        ([str(DATA_DIR / "missing.txt")], "Error: "),
        ([str(DATA_DIR / "tiny4.txt"), "stray"], "Unknown argument: stray"),
    ],
)
def test_binary_errors_exit_1(args: list[str], message: str) -> None:
    """cptp-solve exits 1 with the message on stderr and nothing solved."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run([str(BIN_PATH), *args], capture_output=True, text=True, timeout=60)
    assert result.returncode == 1
    assert message in result.stderr
    assert "Tour:" not in result.stdout


def test_binary_output_has_stage_headers() -> None:
    """cptp-solve prints the expected stage headers."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run(
        [
            str(BIN_PATH),
            str(DATA_DIR / "tiny4.txt"),
            "--time_limit",
            "10",
            "--threads",
            "1",
            "--random_seed",
            "0",
            "--output_flag",
            "true",
        ],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0
    assert "Running HiGHS " in result.stdout
    assert "Lower bounds calculation:" in result.stdout
    assert "fwd_reachable=" in result.stdout
    assert "bwd_reachable=" in result.stdout
    assert "Startup Stage" not in result.stdout
    assert "Construction heuristic:" in result.stdout
    assert "Preprocess:" in result.stdout
    assert "Local search:" in result.stdout
    assert "Preprocess restart:" in result.stdout


def test_binary_version_flag() -> None:
    """cptp-solve --version prints cptp and HiGHS versions, then exits 0."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run(
        [str(BIN_PATH), "--version"],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0
    assert "cptp-solve " in result.stdout
    assert "HiGHS " in result.stdout


def test_binary_output_all_pairs_block_before_local_search() -> None:
    """all_pairs_bounds prints a dedicated block before local search."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run(
        [
            str(BIN_PATH),
            str(DATA_DIR / "tiny4.txt"),
            "--time_limit",
            "10",
            "--threads",
            "1",
            "--random_seed",
            "0",
            "--all_pairs_bounds",
            "true",
            "--output_flag",
            "true",
        ],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0
    assert "Preprocess:" in result.stdout
    assert "Lower bounds all pairs calculation:" in result.stdout
    assert "all_pairs_reachable=" in result.stdout
    assert "Local search:" in result.stdout


def test_binary_output_propagator_summary_format() -> None:
    """Propagator summary uses sweep+chain fixings and no UB-improvements field."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run(
        [
            str(BIN_PATH),
            str(DATA_DIR / "tiny4.txt"),
            "--time_limit",
            "10",
            "--threads",
            "1",
            "--random_seed",
            "0",
            "--output_flag",
            "true",
        ],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0
    assert "Propagator:" in result.stdout
    assert "sweep=" in result.stdout
    assert "UB improvements" not in result.stdout


GAP_INSTANCE = (
    Path(__file__).resolve().parents[2] / "benchmarks/instances/spprclib/B-n52-k7-15.sppcc"
)
# A root-only solve with one separation round stops far from optimal (a gap
# of about 960%, in about a second).
GAP_OPTS = [
    ("output_flag", "false"),
    ("time_limit", "60"),
    ("threads", "1"),
    ("random_seed", "0"),
    ("mip_max_nodes", "1"),
    ("root_sepa_rounds", "1"),
    ("root_sepa_stall", "unlimited"),
]


def test_gap_is_fraction() -> None:
    """result.gap is |objective - bound| / |objective|, a fraction (#187)."""
    model = Model()
    model.set_problem(load(str(GAP_INSTANCE)))
    result = model.solve(GAP_OPTS)
    assert result.status != Status.Optimal
    expected = abs(result.objective - result.bound) / abs(result.objective)
    assert expected > 0.01
    assert result.gap == pytest.approx(expected, rel=1e-6)


def test_binary_prints_gap_as_percent() -> None:
    """cptp-solve's Gap: is 100 times the relative gap (#187)."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    args = [a for key, value in GAP_OPTS for a in (f"--{key}", value)]
    result = subprocess.run(
        [str(BIN_PATH), str(GAP_INSTANCE), *args],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert result.returncode == 0, result.stderr
    match = re.search(r"Objective: (\S+)  Bound: (\S+)  Gap: (\S+)%", result.stdout)
    assert match, result.stdout
    obj, bound, gap_pct = (float(g) for g in match.groups())
    expected = abs(obj - bound) / abs(obj)
    assert expected > 0.01
    assert gap_pct == pytest.approx(100.0 * expected, rel=1e-6)


def test_binary_legacy_aliases_rejected() -> None:
    """Removed legacy aliases are not silently accepted."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    legacy_flags = [
        "--all_pairs_propagation",
        "--heuristic_callback",
        "--heuristic_strategy",
        "--heuristic_budget_ms",
        "--submip_separation",
        "--disable_heuristics",
        "--max_cuts_per_separator",
        "--min_violation_sec",
        "--min_violation_rci",
        "--min_violation_multistar",
        "--min_violation_comb",
        "--min_violation_rglm",
        "--min_violation_spi",
    ]
    for flag in legacy_flags:
        result = subprocess.run(
            [
                str(BIN_PATH),
                str(DATA_DIR / "tiny4.txt"),
                "--time_limit",
                "10",
                "--threads",
                "1",
                "--random_seed",
                "0",
                "--output_flag",
                "true",
                flag,
                "1",
            ],
            capture_output=True,
            text=True,
            timeout=60,
        )
        assert result.returncode == 0, f"{flag} caused non-zero exit"
        assert "HiGHS rejected option" in result.stdout, (
            f"{flag} was silently accepted instead of being rejected by HiGHS"
        )


def test_binary_settings_nondefault_params() -> None:
    """Settings line reports rc_fixing, cut families, and branching sub-params."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run(
        [
            str(BIN_PATH),
            str(DATA_DIR / "tiny4.txt"),
            "--time_limit",
            "10",
            "--threads",
            "1",
            "--random_seed",
            "42",
            "--rc_fixing",
            "off",
            "--enable_rglm",
            "true",
            "--enable_sec",
            "false",
            "--max_cuts_rci",
            "5",
            "--branch_hyper",
            "pairs",
            "--output_flag",
            "true",
        ],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0
    settings_line = ""
    for line in result.stdout.splitlines():
        if "Settings" in line:
            settings_line = line
            break
    assert settings_line, "No Settings line found"
    assert "rc_fixing=off" in settings_line
    assert "enable_rglm=on" in settings_line
    assert "enable_sec=off" in settings_line
    assert "max_cuts_rci=5" in settings_line
    assert "branch_hyper=pairs" in settings_line


def test_binary_output_flag_false_is_silent() -> None:
    """cptp-solve with output_flag=false prints no informational output."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")

    result = subprocess.run(
        [
            str(BIN_PATH),
            str(DATA_DIR / "tiny4.txt"),
            "--time_limit",
            "10",
            "--threads",
            "1",
            "--random_seed",
            "0",
            "--output_flag",
            "false",
        ],
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0
    # output_flag=false suppresses HiGHS + solver internal logging
    # but CLI still prints Instance header and result summary
    assert "Running HiGHS" not in result.stdout
    assert "Startup Stage" not in result.stdout
