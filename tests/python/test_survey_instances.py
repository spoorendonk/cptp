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


def test_areas_are_nested() -> None:
    sites = gen_survey.make_sites(50, "uniform")
    base = gen_survey.build_base(50, "uniform", 25, sites)
    full = {
        i.params[4]: i.areas
        for i in base.instances
        if i.params[3] == gen_survey.MAX_AREAS and i.params[5] == "fixed"
    }
    assert full["apart"][0] == full["overlap"][0]
    for inst in base.instances:
        k, overlap = inst.params[3], inst.params[4] or "apart"
        assert inst.areas == full[overlap][:k], inst.name
