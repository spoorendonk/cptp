"""Run the branch-and-cut on the multi-capacity bases and write its CSV rows.

For each base instance, each number of capacity rows m and each thread
configuration, run cptp-solve on the base (m = 1) or its multicap/ version
and write one row in benchmarks/multicap-bc.csv's columns, which
multicap_table.py reads. A row replaces an earlier one for the same instance,
set, options and limit; other rows and the file's comment lines stay. The
table takes one row per instance, set and options, so a rerun at another limit
belongs in another file (--out). Each row is
written as soon as its run ends. The exit status is 1 when a run printed no
result or had to be stopped.

    python benchmarks/run_multicap.py                       # every base, m, config
    python benchmarks/run_multicap.py --rows 1 2 --configs t1 --bases B-n45-k6-54 \\
        --time-limit 2 --out /tmp/smoke.csv                 # the benchmark smoke

Every run's wall clock is capped: SIGTERM at the limit plus 10 s, SIGKILL 5 s
later; a run stopped so is written with status "Killed", and one that printed
no result, or crashed, with "Error". The published runs
had the machine to themselves, one run at a time, t1 pinned to one physical
core and p8 to eight (--cpus).
"""

import argparse
import csv
import io
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

BENCH = Path(__file__).resolve().parent
INSTANCES = BENCH / "instances"
HEADER = [
    "instance", "set", "obj", "bound", "gap_pct", "time_s", "time_limit", "bb_nodes",
    "status", "timestamp", "machine", "cptp", "options", "note",
]  # fmt: skip
# The ten bases of the published table: six SPPRCLIB, four Roberti Set 3.
BASES = [
    "B-n45-k6-54", "A-n54-k7-149", "B-n57-k7-20", "P-n76-k4-41", "E-n101-k8-291",
    "M-n151-k12-15", "E-n76-k10_a", "P-n101-k4_a", "E-n101-k14_b", "M-n151-k12_a",
]  # fmt: skip
CONFIGS = {
    "t1": "--parallel off --threads 1 --capacity_cut_rows all",
    "p8": "--parallel on --threads 8 --capacity_cut_rows all",
}
RESULT = re.compile(
    r"^Objective: (\S+)  Bound: (\S+)  Gap: (\S+)%  Time: ([0-9.e+-]+)s  Nodes: (\d+)$", re.M
)
STATUS = re.compile(r"^  Status +(.+?)\s*$", re.M)


def instance_path(base: str, m: int) -> Path:
    """The instance file of a base at m capacity rows."""
    for set_name, ext in (("spprclib", ".sppcc"), ("roberti", ".vrp")):
        if m == 1:
            path = INSTANCES / set_name / f"{base}{ext}"
        else:
            path = INSTANCES / "multicap" / set_name / f"m{m}" / f"{base}-m{m}{ext}"
        if path.exists():
            return path
    raise FileNotFoundError(f"no instance for base {base} at m = {m}")


def machine() -> str:
    """The CPU model and logical CPU count, as the committed rows name them."""
    model = ""
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                model = " ".join(line.split(":", 1)[1].split())
                break
    except OSError:
        pass
    return f"{model or 'unknown'} {os.cpu_count() or 0}T"


def revision(solver: Path) -> str:
    """The binary's own `git describe`, from `cptp-solve --version`."""
    result = subprocess.run([str(solver), "--version"], capture_output=True, text=True)
    match = re.match(r"cptp-solve \S+ \((\S+)\)", result.stdout)
    return match.group(1) if match else "unknown"


def run(command: list[str], limit: float) -> tuple[str, int | None]:
    """A run's stdout and exit code, None when the wall-clock cap stopped it.

    The run gets its own process group, which the cap signals whole, so a
    wrapper's children stop with it.
    """
    with subprocess.Popen(
        command, stdout=subprocess.PIPE, text=True, start_new_session=True
    ) as proc:
        try:
            out, _ = proc.communicate(timeout=limit + 10)
            return out, proc.returncode
        except KeyboardInterrupt:  # its own session gets no Ctrl-C: stop it too
            os.killpg(proc.pid, signal.SIGKILL)
            raise
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                out, _ = proc.communicate(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                out, _ = proc.communicate(timeout=5)
            return out, None


def solve(solver: Path, path: Path, options: str, limit: float, cpus: str | None) -> dict[str, str]:
    """One run's CSV fields, from cptp-solve's result line and HiGHS's report."""
    command = [str(solver), str(path), "--time_limit", f"{limit:g}", *options.split()]
    if cpus:
        command = ["taskset", "-c", cpus, *command]
    started = datetime.now().astimezone()
    wall = time.monotonic()
    out, code = run(command, limit)
    wall = time.monotonic() - wall
    result = RESULT.search(out)
    status = STATUS.findall(out)
    obj, bound, gap, secs, nodes = result.groups() if result else ("", "", "", "", "")
    if code is None:
        state = "Killed"
    elif result is None or not status or code not in (0, 1):
        state = "Error"  # no result line or report, or a crash: nothing to count
    else:
        state = status[-1]
    return {
        "instance": path.stem,
        "set": path.parent.relative_to(INSTANCES).as_posix(),
        "obj": obj,
        "bound": bound,
        "gap_pct": gap,
        "time_s": f"{float(secs) if secs else wall:.3f}",
        "time_limit": f"{limit:g}",
        "bb_nodes": nodes,
        "status": state,
        "timestamp": started.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "options": options,
    }


def write_rows(out: Path, rows: list[dict[str, str]]) -> None:
    """Merge rows into the CSV: same instance, set, options and limit replace, the rest stay.

    The file is replaced whole, so a stopped write leaves the old one.
    """
    comments: list[str] = []
    kept: list[dict[str, str]] = []
    if out.exists():
        lines = out.read_text().splitlines(keepends=True)
        comments = [line for line in lines if line.startswith("#")]
        data = [line for line in lines if not line.startswith("#")]
        new = {_key(r) for r in rows}
        kept = [r for r in csv.DictReader(data) if _key(r) not in new]
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=HEADER, lineterminator="\n")
    writer.writeheader()
    writer.writerows([*kept, *rows])
    temp = out.with_name(f".{out.name}.tmp")
    temp.write_text("".join(comments) + buffer.getvalue())
    os.replace(temp, out)


def _key(row: dict[str, str]) -> tuple[str, str, str, str]:
    """What makes two rows the same run."""
    return row["instance"], row["set"], row["options"], row["time_limit"]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--solve", type=Path, default=BENCH.parent / "build" / "cptp-solve")
    parser.add_argument("--out", type=Path, default=BENCH / "multicap-bc.csv")
    parser.add_argument("--time-limit", type=float, default=600.0)
    parser.add_argument("--rows", type=int, nargs="+", default=[1, 2, 5, 10], metavar="M")
    parser.add_argument("--configs", nargs="+", choices=CONFIGS, default=list(CONFIGS))
    parser.add_argument("--bases", nargs="+", default=BASES, metavar="BASE")
    parser.add_argument("--cpus", help="taskset CPU list to pin each run to, e.g. 0 or 0-7")
    parser.add_argument("--note", default="", help="free text for each row's note column")
    args = parser.parse_args(argv)
    if "\n" in args.note:
        parser.error("--note must be one line")
    args.solve = args.solve.resolve()  # ./cptp-solve runs that file, not one on PATH

    if not args.solve.exists():
        print(f"{args.solve}: not found; build cptp-solve first", file=sys.stderr)
        return 1
    if not args.out.parent.is_dir():
        print(f"{args.out.parent}: no such directory", file=sys.stderr)
        return 1
    if args.cpus and shutil.which("taskset") is None:
        print("--cpus needs taskset, which is not on PATH", file=sys.stderr)
        return 1
    try:
        paths = [(b, m, instance_path(b, m)) for b in args.bases for m in args.rows]
    except FileNotFoundError as e:
        print(e, file=sys.stderr)
        return 1

    common = {"machine": machine(), "cptp": revision(args.solve), "note": args.note}
    failed = 0
    for config in args.configs:
        for base, m, path in paths:
            row = {**solve(args.solve, path, CONFIGS[config], args.time_limit, args.cpus), **common}
            write_rows(args.out, [row])  # after each run, so a stopped sweep keeps what ran
            print(f"{config} m={m} {base}: {row['status']}, {row['time_s']} s", flush=True)
            failed += row["status"] in ("Error", "Killed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
