"""The README's examples run as written and print what they say they print."""

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
README = (REPO_ROOT / "README.md").read_text()
# As in test_solver.py: ctest's python_tests names the binary under test and
# runs without site, which a child interpreter keeps.
BIN_PATH = Path(os.environ.get("CPTP_SOLVE", REPO_ROOT / "build" / "cptp-solve"))
PYTHON = [sys.executable, *(["-S"] if sys.flags.no_site else [])]


def _blocks(language: str, after: str) -> list[str]:
    """The fenced `language` blocks of the README section headed `after`."""
    start = README.index(f"\n{after}\n")
    end = README.find("\n## ", start + 1)
    section = README[start : end if end != -1 else None]
    return re.findall(rf"^```{language}\n(.*?)^```$", section, flags=re.S | re.M)


def test_python_quickstart_prints_its_comments() -> None:
    """Each print in the Python quickstart prints the value its comment names."""
    (code,) = _blocks("python", "### Python")
    prints = [line for line in code.splitlines() if line.startswith("print(")]
    assert any("  # " in line for line in prints), "no print in the quickstart names its output"

    result = subprocess.run(
        [*PYTHON, "-c", code], cwd=REPO_ROOT, capture_output=True, text=True, timeout=120
    )
    assert result.returncode == 0, result.stderr
    # The solver's log, on by default as in cptp-solve, comes first: the solver
    # writes it while it runs, and the prints after it.
    printed = result.stdout.splitlines()[-len(prints) :]
    assert len(printed) == len(prints), result.stdout
    for line, out in zip(prints, printed, strict=True):
        if "  # " in line:
            assert out == line.split("  # ", 1)[1], line


def test_console_quickstart_matches_cptp_solve() -> None:
    """The command-line quickstart's commands print its Instance, Tour/Path and
    Objective lines, with any time."""
    if not BIN_PATH.exists():
        pytest.skip("cptp-solve binary not built")
    (console,) = _blocks("console", "### Command line")
    runs = re.split(r"^\$ ", console, flags=re.M)[1:]
    assert len(runs) == 2
    for run in runs:
        command, *shown = run.splitlines()
        args = command.split()
        assert args[0] == "./build/cptp-solve"
        result = subprocess.run(
            [str(BIN_PATH), *args[1:]], cwd=REPO_ROOT, capture_output=True, text=True, timeout=60
        )
        assert result.returncode == 0, result.stderr
        stdout = result.stdout.splitlines()
        for line in shown:
            if line in ("", "..."):
                continue
            pattern = re.escape(line).replace(re.escape("<seconds>"), r"[0-9.e+-]+")
            assert any(re.fullmatch(pattern, out) for out in stdout), (line, result.stdout)
