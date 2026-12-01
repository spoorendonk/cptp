"""The multi-capacity results table, built from the committed run CSVs.

Each cell gives the instances solved within the time limit and the shifted
geometric mean time (shift 1 s; an unsolved run counts as its limit), per
number of capacity rows m and per solver: the branch-and-cut on one thread and
on eight (benchmarks/multicap-bc.csv, written by run_multicap.py), and
PathWyse's PWDefault and PWBucket (multicap-PWDefault.csv and
multicap-PWBucket.csv, written by compare_pathwyse.py).

    python benchmarks/multicap_table.py                  # print the table
    python benchmarks/multicap_table.py --check README.md docs/results.md

--check compares the table between each file's results markers with the
generated one and exits 1, naming the file, when they differ. --bc and the
PathWyse CSV options read other files, as the benchmark smoke does; a column
without rows prints "-".
"""

import argparse
import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

BENCH = Path(__file__).resolve().parent
LIMIT = 600.0  # seconds, PathWyse's limit (its rows do not name one)
SHIFT = 1.0  # seconds, the shift of the geometric mean
BC_GAP = 0.01  # percent, HiGHS's default mip_rel_gap
ROWS = (1, 2, 5, 10)
START = "<!-- results:start -->"
END = "<!-- results:end -->"

# Column header -> the B&C run's options column, or the PathWyse algo column.
BC_COLUMNS = {
    "Branch-and-cut, 1 thread": "--parallel off --threads 1 --capacity_cut_rows all",
    "Branch-and-cut, 8 threads": "--parallel on --threads 8 --capacity_cut_rows all",
}
PW_COLUMNS = {"PathWyse `PWDefault`": "PWDefault", "PathWyse `PWBucket`": "PWBucket"}


def read_rows(path: Path) -> list[dict[str, str]]:
    """The data rows of a run CSV, whose comment lines start with '#'."""
    with path.open(newline="") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def rows_of(set_name: str) -> int:
    """The number of capacity rows of an instance set: 'spprclib' is 1, 'multicap/roberti/m5' 5."""
    match = re.fullmatch(r"multicap/\w+/m(\d+)", set_name)
    return int(match.group(1)) if match else 1


def bc_time(row: dict[str, str]) -> tuple[float, bool]:
    """A branch-and-cut run's time and whether it solved: it printed a result,
    was not stopped or failed, and closed the gap to HiGHS's tolerance within
    its limit. An unsolved run counts as its limit."""
    limit = float(row["time_limit"])
    try:
        gap, secs = float(row["gap_pct"]), float(row["time_s"])
    except ValueError:  # no result line
        return limit, False
    solved = row["status"] not in ("Killed", "Error") and gap <= BC_GAP and secs <= limit
    return (secs if solved else limit), solved


def pw_time(row: dict[str, str]) -> tuple[float, bool]:
    """A PathWyse run's time and whether it ended optimal within the limit."""
    solved = row["status"] == "Optimal" and float(row["time_s"]) <= LIMIT
    return (float(row["time_s"]) if solved else LIMIT), solved


def cell(runs: list[tuple[float, bool]]) -> str:
    """'solved, shifted geometric mean' of (time, solved) runs."""
    if not runs:
        return "-"
    solved = sum(ok for _, ok in runs)
    logs = [math.log(t + SHIFT) for t, _ in runs]
    mean = math.exp(sum(logs) / len(logs)) - SHIFT
    return f"{solved}, {mean:.1f} s"


def table(bc: Path, pw: dict[str, Path]) -> str:
    """The markdown table, one row per m, one column per solver."""
    times: dict[tuple[str, int], list[tuple[float, bool]]] = defaultdict(list)
    by_options = {v: k for k, v in BC_COLUMNS.items()}
    seen: set[tuple[str, str, str]] = set()
    for row in read_rows(bc):
        column = by_options.get(row["options"])
        if column is not None:
            run = (row["instance"], row["set"], row["options"])
            if run in seen:  # e.g. a rerun at another limit: one run per cell entry
                raise ValueError(f"{bc}: more than one row for {' '.join(run)}")
            seen.add(run)
            times[column, rows_of(row["set"])].append(bc_time(row))
    for column, algo in PW_COLUMNS.items():
        for row in read_rows(pw[algo]):
            if row["algo"] == algo:
                times[column, rows_of(row["set"])].append(pw_time(row))

    columns = [*BC_COLUMNS, *PW_COLUMNS]
    lines = [
        "| m | " + " | ".join(columns) + " |",
        "|---|" + "---|" * len(columns),
    ]
    for m in ROWS:
        cells = [cell(times[c, m]) for c in columns]
        lines.append(f"| {m} | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def marked(path: Path) -> str | None:
    """The text between a file's results markers, None without them."""
    text = path.read_text()
    start, end = text.find(START), text.find(END)
    if start == -1 or end < start:
        return None
    return text[start + len(START) : end].strip("\n") + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--bc", type=Path, default=BENCH / "multicap-bc.csv")
    parser.add_argument("--pwdefault", type=Path, default=BENCH / "multicap-PWDefault.csv")
    parser.add_argument("--pwbucket", type=Path, default=BENCH / "multicap-PWBucket.csv")
    parser.add_argument(
        "--check", nargs="+", type=Path, metavar="FILE", help="compare each file's marked table"
    )
    args = parser.parse_args(argv)

    try:
        generated = table(args.bc, {"PWDefault": args.pwdefault, "PWBucket": args.pwbucket})
    except ValueError as e:
        print(e, file=sys.stderr)
        return 1
    if not args.check:
        sys.stdout.write(generated)
        return 0
    failed = False
    for path in args.check:
        found = marked(path)
        if found is None:
            print(f"{path}: no {START} ... {END} markers", file=sys.stderr)
            failed = True
        elif found != generated:
            print(f"{path}: the results table differs from the generated one:", file=sys.stderr)
            sys.stderr.write(generated)
            failed = True
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
