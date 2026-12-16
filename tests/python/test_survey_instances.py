"""The drone survey instances (#246) regenerate byte for byte and meet their spec.

The whole set takes minutes to generate, so ctest regenerates n = 50 only, which
covers the committed smoke subset; ``CPTP_SURVEY=1`` runs the full ``--check``.
"""

import csv
import hashlib
import os
import subprocess
import sys
from pathlib import Path

import cptp
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))
import gen_survey  # noqa: E402

SMOKE = gen_survey.COMMITTED


@pytest.fixture(scope="module")
def n50() -> dict[str, bytes]:
    return gen_survey.generate((50,))


def test_smoke_regenerates_byte_for_byte(n50: dict[str, bytes]) -> None:
    for rel in gen_survey.smoke_paths():
        assert (SMOKE / rel).read_bytes() == n50[rel], rel
    committed = {
        rel: digest
        for digest, rel in (
            s.split("  ", 1) for s in (SMOKE / "manifest.sha256").read_text().splitlines()
        )
    }
    for rel, data in n50.items():
        if rel.startswith("n50/"):
            assert committed[rel] == hashlib.sha256(data).hexdigest(), rel
    assert sum(rel.startswith("n50/") for rel in committed) == sum(
        r.startswith("n50/") for r in n50
    )
    rows = [s for s in (SMOKE / "settings.csv").read_text().splitlines() if s.startswith("n50/")]
    assert rows == n50["settings.csv"].decode().splitlines()[1:]


def test_settings_cover_the_whole_set() -> None:
    with (SMOKE / "settings.csv").open() as f:
        rows = list(csv.DictReader(f))
    per_base = 2 * (1 + 1 + 4 * len(gen_survey.AREA_COUNTS))  # costs x settings
    assert len(rows) == len(gen_survey.NS) * 2 * 3 * per_base == 672
    assert len({r["file"] for r in rows}) == len(rows)


@pytest.mark.skipif(os.environ.get("CPTP_SURVEY") != "1", reason="CPTP_SURVEY=1: minutes")
def test_whole_set_matches_the_manifest() -> None:
    result = subprocess.run(
        [sys.executable, str(REPO_ROOT / "benchmarks" / "gen_survey.py"), "--check"],
        capture_output=True,
        text=True,
        timeout=1800,
        check=False,
    )
    assert result.returncode == 0, result.stderr


def _uses(problem: cptp.Problem, tour: list[int]) -> tuple[list[float], float]:
    """Each edge row's use and the storage of a closed tour from the source."""
    index = {(min(a, b), max(a, b)): e for e, (a, b) in enumerate(problem.graph_edges())}
    closed = [problem.source, *tour, problem.source]
    edges = [
        index[min(a, b), max(a, b)] for a, b in zip(closed[:-1], closed[1:], strict=True) if a != b
    ]
    amounts, nodes = problem.edge_amounts, problem.edge_node_amounts
    uses = [
        float(sum(amounts[r][e] for e in edges) + sum(nodes[r][i] for i in set(closed)))
        for r in range(problem.num_edge_rows)
    ]
    return uses, float(sum(problem.demand_rows[0][i] for i in tour))


def _fits(problem: cptp.Problem, tour: list[int]) -> bool:
    uses, stored = _uses(problem, tour)
    limits = problem.edge_limits
    return stored <= problem.capacity and all(u <= c for u, c in zip(uses, limits, strict=True))


@pytest.mark.parametrize("rel", gen_survey.smoke_paths())
def test_smoke_file_is_feasible_and_solves(rel: str) -> None:
    problem = cptp.load(str(SMOKE / rel))
    assert _fits(problem, [])
    sites = [i for i in range(problem.num_nodes) if i != problem.source]
    assert any(_fits(problem, [i, j]) for i in sites for j in sites if i < j)
    model = cptp.Model()
    model.set_problem(problem)
    result = model.solve([("time_limit", "60"), ("threads", "1"), ("output_flag", "false")])
    assert result.status.name == "Optimal"
    tour = [int(v) for v in result.tour if int(v) != problem.source]
    assert len(tour) >= 2 and _fits(problem, tour)


Parts = tuple[list[str], list[str], dict[str, list[str]], list[list[str]]]


def _parts(text: str) -> Parts:
    """AREA lines, EDGE_LIMIT values, resource lines per row and node amount rows."""
    lines = text.splitlines()
    areas = [s for s in lines if s.startswith("AREA :")]
    limits = next(s.split(":", 1)[1].split() for s in lines if s.startswith("EDGE_LIMIT"))
    res = lines[lines.index("EDGE_RESOURCE_SECTION") + 1 : lines.index("NODE_AMOUNT_SECTION")]
    by_row: dict[str, list[str]] = {}
    for s in res:
        by_row.setdefault(s.split()[0], []).append(s)
    nodes = lines[lines.index("NODE_AMOUNT_SECTION") + 1 : lines.index("DEPOT_SECTION")]
    return areas, limits, by_row, [s.split() for s in nodes]


@pytest.mark.parametrize("layout", gen_survey.LAYOUTS)
@pytest.mark.parametrize("tour", gen_survey.TOURS)
@pytest.mark.parametrize("cost", gen_survey.COSTS)
def test_area_rows_are_nested(n50: dict[str, bytes], layout: str, tour: int, cost: str) -> None:
    """k areas are the first k rows of the 10-area file; area 1 the same in both modes."""
    k_max = gen_survey.MAX_AREAS

    def parts(k: int, overlap: str, series: str) -> Parts:
        rel = f"n50/{gen_survey.name_of(50, layout, tour, k, overlap, series, cost)}.vrp"
        return _parts(n50[rel].decode())

    full = {mode: parts(k_max, mode, "fixed") for mode in gen_survey.OVERLAPS}
    assert full["apart"][0][0] == full["overlap"][0][0]
    for k in (0, 1, *gen_survey.AREA_COUNTS):
        for overlap, series, _ in gen_survey.settings_of(k):
            areas, limits, by_row, nodes = parts(k, overlap, series)
            f_areas, f_limits, f_rows, f_nodes = full[overlap or "apart"]
            assert len(areas) == k and areas == f_areas[:k]
            assert by_row == {r: f_rows[r] for r in f_rows if int(r) <= k + 1}
            assert nodes == [row[: k + 2] for row in f_nodes]
            assert len(limits) == k + 1 and limits[0] == f_limits[0]
            if series != "loosened":
                assert limits == f_limits[: k + 1]
