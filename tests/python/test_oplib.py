"""OPLib orienteering instances solve to their published optima (#243).

Opt-in, as it downloads: CPTP_OPLIB=1 uv run pytest tests/python/test_oplib.py.
The files come from bcamath-ds/OPLib at a pinned commit and are checked
against their SHA-256; nothing is committed, as that repository states no
licence. The optima are from Kobeaga, Merino and Lozano, "A revisited
branch-and-cut algorithm for large-scale orienteering problems",
arXiv 2011.02743v2, Appendix B, Tables 13 and 15 (LB = UB).
"""

import hashlib
import os
import urllib.request
from pathlib import Path

import pytest
from cptp import Model, Status, load

pytestmark = pytest.mark.skipif(
    os.environ.get("CPTP_OPLIB") != "1", reason="downloads OPLib files: set CPTP_OPLIB=1"
)

COMMIT = "823ac3e8c156d45e868c295ee1c95c3fee05bdd2"
URL = f"https://raw.githubusercontent.com/bcamath-ds/OPLib/{COMMIT}/instances"
OPTS = [("time_limit", "120"), ("output_flag", "false")]

# (generation, name, SHA-256, optimal score)
INSTANCES = [
    (
        "gen1",
        "eil51-gen1-50",
        "dff33b5cef4071f7fb1807526719d2639470c4246d55b7836f62c46fc3273e9b",
        29,
    ),
    (
        "gen2",
        "berlin52-gen2-50",
        "66d9f866cd417960a8b90abb0425e9900ea44833e558f4f4ee7dd4deddf234ae",
        1897,
    ),
    (
        "gen1",
        "st70-gen1-50",
        "fe9864cdb2c341e1e6ece1a8c83b07f1e0952897e7e4400bb82020c813266864",
        43,
    ),
    (
        "gen2",
        "st70-gen2-50",
        "693e461e22db818dc848d884d01d4e0cf9413dcd67715ecda4ff0fe6c9923d93",
        2286,
    ),
]


@pytest.mark.parametrize(("generation", "name", "sha256", "score"), INSTANCES)
def test_oplib_optimum(tmp_path: Path, generation: str, name: str, sha256: str, score: int) -> None:
    with urllib.request.urlopen(f"{URL}/{generation}/{name}.oplib", timeout=60) as response:
        data: bytes = response.read()
    assert hashlib.sha256(data).hexdigest() == sha256
    path = tmp_path / f"{name}.oplib"
    path.write_bytes(data)

    prob = load(str(path))
    assert prob.num_edge_rows == 1
    model = Model()
    model.set_problem(prob)
    result = model.solve(OPTS)
    assert result.status == Status.Optimal
    # The travel costs nothing: the objective is minus the score.
    assert result.objective == pytest.approx(-score)
