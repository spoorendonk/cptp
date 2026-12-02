"""multicap_table.py --check-logs on branch-and-cut rows (#233).

Each case writes one run's log, as run_multicap.py --logs keeps it (cptp-solve's
output, then the trailer line with how the run ended), and the row
run_multicap.py would write for it, then checks that the row passes, or that a
changed row fails.
"""

import gzip
import subprocess
import sys
from pathlib import Path

import pytest

BENCH = Path(__file__).resolve().parents[2] / "benchmarks"
TABLE = BENCH / "multicap_table.py"
BC_HEADER = (
    "instance,set,obj,bound,gap_pct,time_s,time_limit,bb_nodes,status,timestamp,machine,cptp,"
    "options,note\n"
)
PW_HEADER = "instance,set,algo,obj,time_s,status,timestamp,machine,pathwyse,note\n"
T1 = "--parallel off --threads 1 --capacity_cut_rows all"

SOLVED = (
    "  Status            Optimal\nObjective: -42  Bound: -42  Gap: 0%  Time: 1.2345s  Nodes: 7\n"
)
STOPPED = "  Status            Time limit reached\n"  # no result line: stopped mid-solve


def check(tmp_path: Path, output: str, end: str, fields: str) -> subprocess.CompletedProcess[str]:
    """--check-logs over one t1 row (`fields`: obj..status) and its log."""
    logs = tmp_path / "logs"
    (logs / "t1").mkdir(parents=True)
    log = output + f"--- run_multicap: {end} ---\n"
    (logs / "t1" / "tiny.log.gz").write_bytes(gzip.compress(log.encode(), mtime=0))
    bc, pw = tmp_path / "bc.csv", tmp_path / "pw.csv"
    bc.write_text(BC_HEADER + f'tiny,spprclib,{fields},t,m,v,{T1},""\n')
    pw.write_text(PW_HEADER)
    cmd = [sys.executable, str(TABLE), "--bc", str(bc), "--pwdefault", str(pw)]
    cmd += ["--pwbucket", str(pw), "--check-logs", str(logs)]
    return subprocess.run(cmd, capture_output=True, text=True, timeout=60, check=False)


@pytest.mark.parametrize(
    ("output", "end", "fields"),
    [
        (SOLVED, "exit 0, wall 1.300 s", "-42,-42,0,1.234,600,7,Optimal"),
        # A crash after the result line: the row keeps the result, as Error.
        (SOLVED, "exit -11, wall 1.300 s", "-42,-42,0,1.234,600,7,Error"),
        # The cap stopped it before a result: Killed, timed by the wall clock.
        (STOPPED, "killed, wall 610.000 s", ",,,610.000,600,,Killed"),
    ],
    ids=["solved", "crashed-after-result", "killed"],
)
def test_row_matches_its_log(tmp_path: Path, output: str, end: str, fields: str) -> None:
    proc = check(tmp_path, output, end, fields)
    assert proc.returncode == 0, proc.stderr


@pytest.mark.parametrize(
    ("output", "end", "fields", "error"),
    [
        (SOLVED, "exit 0, wall 1.300 s", "-41,-42,0,1.234,600,7,Optimal", "obj -41, log -42"),
        (
            SOLVED,
            "exit 0, wall 1.300 s",
            "-42,-42,0,1.234,600,7,Error",
            "status Error, log Optimal",
        ),
        (
            SOLVED,
            "exit -11, wall 1.300 s",
            "-42,-42,0,1.234,600,7,Optimal",
            "status Optimal, log Error",
        ),
        # A Killed row that claims a result its log does not have.
        (STOPPED, "killed, wall 610.000 s", "-42,,,610.000,600,,Killed", "obj -42, log (empty)"),
    ],
    ids=["objective", "status", "crash", "killed-with-result"],
)
def test_row_its_log_does_not_back_fails(
    tmp_path: Path, output: str, end: str, fields: str, error: str
) -> None:
    proc = check(tmp_path, output, end, fields)
    assert proc.returncode == 1
    assert f"t1/tiny.log.gz: {error}" in proc.stderr


def test_log_without_trailer_fails(tmp_path: Path) -> None:
    logs = tmp_path / "logs"
    proc = check(tmp_path, SOLVED, "exit 0, wall 1.300 s", "-42,-42,0,1.234,600,7,Optimal")
    assert proc.returncode == 0, proc.stderr
    (logs / "t1" / "tiny.log.gz").write_bytes(gzip.compress(SOLVED.encode(), mtime=0))
    cmd = [sys.executable, str(TABLE), "--bc", str(tmp_path / "bc.csv")]
    cmd += ["--pwdefault", str(tmp_path / "pw.csv"), "--pwbucket", str(tmp_path / "pw.csv")]
    proc = subprocess.run(
        [*cmd, "--check-logs", str(logs)], capture_output=True, text=True, timeout=60, check=False
    )
    assert proc.returncode == 1
    assert "no run_multicap trailer line" in proc.stderr


def test_unreadable_log_is_an_error_line(tmp_path: Path) -> None:
    proc = check(tmp_path, SOLVED, "exit 0, wall 1.300 s", "-42,-42,0,1.234,600,7,Optimal")
    assert proc.returncode == 0, proc.stderr
    log = tmp_path / "logs" / "t1" / "tiny.log.gz"
    log.write_bytes(log.read_bytes()[:20])  # cut short, as a stopped write would leave it
    cmd = [sys.executable, str(TABLE), "--bc", str(tmp_path / "bc.csv")]
    cmd += ["--pwdefault", str(tmp_path / "pw.csv"), "--pwbucket", str(tmp_path / "pw.csv")]
    cmd += ["--check-logs", str(tmp_path / "logs")]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60, check=False)
    assert proc.returncode == 1
    assert "t1/tiny.log.gz: not a readable gzipped log" in proc.stderr
    assert "Traceback" not in proc.stderr


def test_runner_refuses_logs_it_cannot_keep_before_running(tmp_path: Path) -> None:
    taken = tmp_path / "taken"
    taken.write_text("a file, not a directory")
    cmd = [sys.executable, str(BENCH / "run_multicap.py"), "--solve", sys.executable]
    cmd += ["--out", str(tmp_path / "bc.csv"), "--logs", str(taken / "logs")]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60, check=False)
    assert proc.returncode == 1
    assert "cannot keep logs there" in proc.stderr
    assert not (tmp_path / "bc.csv").exists()
