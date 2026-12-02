"""The results numbers of README.md and docs/results.md, built from the committed run CSVs.

The results block is the multi-capacity table: each cell gives the instances
solved within the time limit and the shifted geometric mean time (shift 1 s;
an unsolved run counts as its limit), per number of capacity rows m and per
solver: the branch-and-cut on one thread and on eight
(benchmarks/multicap-bc.csv, written by run_multicap.py), and PathWyse's
PWDefault and PWBucket (multicap-PWDefault.csv and multicap-PWBucket.csv,
written by compare_pathwyse.py). The findings block says what the same runs
show: how much faster eight threads are than one, whether the solvers agree
on the objectives they prove, and which branch-and-cut objectives no PathWyse
run confirms. The arxiv block is the table of the
preprint's first version, from benchmarks/cptp.csv.

    python benchmarks/multicap_table.py                  # print the table
    python benchmarks/multicap_table.py --check README.md \
        docs/results.md=results,findings,arxiv          # the docs' blocks
    python benchmarks/multicap_table.py --bc runs/bc.csv --check-logs runs/logs   # new rows

--check compares each block between a file's markers with the generated one
and exits 1, naming the file, when they differ, a block named after the file
(=BLOCK,...; results by default) is missing, or a block's markers are
unpaired. Run logs are not committed: the rows are the record. To check new
rows before committing them, --check-logs DIR reads the logs the runners kept
(DIR/<config or algo>/<instance>.log.gz, from run_multicap.py --logs DIR and
compare_pathwyse.py --logs DIR/<algo>) and exits 1 when a counted row's result
differs from what its log says, or a row has no log or a log no row. --bc and
the PathWyse CSV options read other files, as the benchmark smoke does; a
column without rows prints "-".
"""

import argparse
import csv
import gzip
import math
import re
import sys
from collections import defaultdict
from collections.abc import Callable
from pathlib import Path

from run_multicap import CONFIGS, parse_trailer, result_fields

BENCH = Path(__file__).resolve().parent
LIMIT = 600.0  # seconds, PathWyse's limit (its rows do not name one)
SHIFT = 1.0  # seconds, the shift of the geometric mean
BC_GAP = 0.01  # percent, HiGHS's default mip_rel_gap
ROWS = (1, 2, 5, 10)

# Column header -> the B&C run's options column, or the PathWyse algo column.
BC_COLUMNS = {
    "Branch-and-cut, 1 thread": CONFIGS["t1"],
    "Branch-and-cut, 8 threads": CONFIGS["p8"],
}
PW_COLUMNS = {"PathWyse `PWDefault`": "PWDefault", "PathWyse `PWBucket`": "PWBucket"}
# The preprint's sets in benchmarks/cptp.csv: Roberti Set 3 names end in _a or _b.
ARXIV_SETS = {"SPPRCLIB": False, "Roberti Set 3": True}
BLOCKS = ("results", "findings", "arxiv")  # the generated blocks, by marker name
# Objectives (base, m) rechecked on main after the chain fixing fix (#222,
# 2026-12-01; one thread, untimed): each held, proven optimal. The findings
# block says so only of these.
RECHECKED = {
    ("B-n57-k7-20", 1),
    ("B-n57-k7-20", 5),
    ("B-n57-k7-20", 10),
    ("M-n151-k12-15", 10),
    ("P-n76-k4-41", 10),
}

Run = tuple[float, bool, float | None]  # time, solved, objective


def read_rows(path: Path) -> list[dict[str, str]]:
    """The data rows of a run CSV, whose comment lines start with '#'."""
    with path.open(newline="") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def rows_of(set_name: str) -> int:
    """The number of capacity rows of an instance set: 'spprclib' is 1, 'multicap/roberti/m5' 5."""
    match = re.fullmatch(r"multicap/\w+/m(\d+)", set_name)
    return int(match.group(1)) if match else 1


def base_of(instance: str) -> str:
    """The base an instance was made from: 'B-n45-k6-54-m5' is 'B-n45-k6-54'."""
    return re.sub(r"-m\d+$", "", instance)


def bc_time(row: dict[str, str]) -> Run:
    """A branch-and-cut run's time, whether it solved and its objective: it
    solved when it printed a result, was not stopped or failed, and closed the
    gap to HiGHS's tolerance within its limit. An unsolved run counts as its
    limit."""
    limit = float(row["time_limit"])
    try:
        gap, secs = float(row["gap_pct"]), float(row["time_s"])
    except ValueError:  # no result line
        return limit, False, None
    solved = row["status"] not in ("Killed", "Error") and gap <= BC_GAP and secs <= limit
    return (secs if solved else limit), solved, float(row["obj"])


def pw_time(row: dict[str, str]) -> Run:
    """A PathWyse run's time, whether it ended optimal within the limit, and its objective."""
    solved = row["status"] == "Optimal" and float(row["time_s"]) <= LIMIT
    return (
        (float(row["time_s"]) if solved else LIMIT),
        solved,
        (float(row["obj"]) if solved else None),
    )


def sgm(times: list[float]) -> float:
    """The shifted geometric mean of times."""
    return math.exp(sum(math.log(t + SHIFT) for t in times) / len(times)) - SHIFT


def cell(runs: list[Run]) -> str:
    """'solved, shifted geometric mean' of runs."""
    if not runs:
        return "-"
    solved = sum(ok for _, ok, _ in runs)
    return f"{solved}, {sgm([t for t, _, _ in runs]):.1f} s"


def collect(bc: Path, pw: dict[str, Path]) -> dict[tuple[str, int], dict[str, Run]]:
    """Every run, by column and m, then by base."""
    runs: dict[tuple[str, int], dict[str, Run]] = defaultdict(dict)
    by_options = {v: k for k, v in BC_COLUMNS.items()}
    seen: set[tuple[str, str, str]] = set()
    for row in read_rows(bc):
        column = by_options.get(row["options"])
        if column is not None:
            run = (row["instance"], row["set"], row["options"])
            if run in seen:  # e.g. a rerun at another limit: one run per cell entry
                raise ValueError(f"{bc}: more than one row for {' '.join(run)}")
            seen.add(run)
            runs[column, rows_of(row["set"])][base_of(row["instance"])] = bc_time(row)
    for column, algo in PW_COLUMNS.items():
        for row in read_rows(pw[algo]):
            if row["algo"] == algo:
                run = (row["instance"], row["set"], algo)
                if run in seen:
                    raise ValueError(f"{pw[algo]}: more than one row for {' '.join(run)}")
                seen.add(run)
                runs[column, rows_of(row["set"])][base_of(row["instance"])] = pw_time(row)
    return runs


def table(runs: dict[tuple[str, int], dict[str, Run]]) -> str:
    """The markdown table, one row per m, one column per solver."""
    columns = [*BC_COLUMNS, *PW_COLUMNS]
    lines = [
        "| m | " + " | ".join(columns) + " |",
        "|---|" + "---|" * len(columns),
    ]
    for m in ROWS:
        cells = [cell(list(runs[c, m].values())) for c in columns]
        lines.append(f"| {m} | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def speedup(runs: dict[tuple[str, int], dict[str, Run]]) -> str:
    """The bullet on how much faster eight threads are than one, per m."""
    one, eight = BC_COLUMNS
    ratios = [
        sgm([t for t, _, _ in runs[one, m].values()])
        / sgm([t for t, _, _ in runs[eight, m].values()])
        for m in ROWS
        if runs[one, m] and runs[eight, m]
    ]
    if not ratios:
        raise ValueError("no m has both one- and eight-thread branch-and-cut runs")
    low, high = f"{min(ratios):.1f}", f"{max(ratios):.1f}"
    span = low if low == high else f"{low} to {high}"
    return (
        f"- Eight threads make the branch-and-cut {span} times faster than one "
        "(shifted geometric mean, per m)."
    )


def agreement(runs: dict[tuple[str, int], dict[str, Run]]) -> str:
    """The bullet on whether the solvers prove the same objectives."""
    shared = differ = 0
    for m in ROWS:
        bases = set().union(*(runs[c, m] for c in [*BC_COLUMNS, *PW_COLUMNS]))
        for base in bases:
            objs = [
                run[2]
                for c in [*BC_COLUMNS, *PW_COLUMNS]
                if (run := runs[c, m].get(base)) is not None and run[1] and run[2] is not None
            ]
            if len(objs) >= 2:
                shared += 1
                differ += max(objs) - min(objs) > 1e-6 * max(1.0, *map(abs, objs))
    if differ == 0:
        return "- Every instance solved by two or more of them gets the same objective from each."
    return (
        f"- Of the {shared} instances solved by two or more of them, {differ} get "
        "different objectives."
    )


def unconfirmed(runs: dict[tuple[str, int], dict[str, Run]]) -> str | None:
    """The bullet on branch-and-cut objectives no PathWyse run confirms, and
    which of them RECHECKED holds; None when there are none."""
    by_base: dict[str, list[int]] = defaultdict(list)
    for m in ROWS:
        for base in sorted(set().union(*(runs[c, m] for c in BC_COLUMNS))):
            by_bc = any(runs[c, m].get(base, (0, False, None))[1] for c in BC_COLUMNS)
            by_pw = any(runs[c, m].get(base, (0, False, None))[1] for c in PW_COLUMNS)
            if by_bc and not by_pw:
                by_base[base].append(m)
    if not by_base:
        return None
    listed = ", ".join(
        f"{base} (m = {', '.join(map(str, ms))})" for base, ms in sorted(by_base.items())
    )
    pairs = {(base, m) for base, ms in by_base.items() for m in ms}
    rechecked = len(pairs & RECHECKED)
    head = f"- {len(pairs)} branch-and-cut objectives no PathWyse run confirms: {listed}"
    if rechecked == 0:
        return f"{head}; none was rechecked."
    which = f"all {rechecked}" if rechecked == len(pairs) else f"{rechecked} of them"
    return (
        f"{head}; {which} were rechecked on main with the chain fixing fix (one thread, "
        "untimed) and hold, proven optimal."
    )


def findings(runs: dict[tuple[str, int], dict[str, Run]]) -> str:
    """The findings block: speed-up, agreement, unconfirmed objectives."""
    lines = [speedup(runs), agreement(runs), unconfirmed(runs)]
    return "\n".join(line for line in lines if line is not None) + "\n"


def arxiv(cptp_csv: Path) -> str:
    """The preprint's table: instances proven optimal within the limit, per set."""
    rows = read_rows(cptp_csv)
    lines = ["| Set | Instances | Solved | Rate |", "|---|--:|--:|--:|"]
    for name, roberti in ARXIV_SETS.items():
        runs = [r for r in rows if bool(re.search(r"_[ab]$", r["instance"])) == roberti]
        if not runs:
            raise ValueError(f"{cptp_csv}: no {name} rows")
        solved = sum(
            r["gap_pct"] not in ("", "inf")
            and float(r["gap_pct"]) <= BC_GAP
            and float(r["time_s"]) <= float(r["time_limit"])
            for r in runs
        )
        sizes = [int(r["nodes_graph"]) for r in runs]
        lines.append(
            f"| {name} ({min(sizes)}–{max(sizes)} nodes) | {len(runs)} | {solved} | "
            f"{round(100 * solved / len(runs))}% |"
        )
    return "\n".join(lines) + "\n"


def marked(text: str, name: str) -> str | None:
    """The text between a block's markers, None without them; ValueError if unpaired."""
    start_mark, end_mark = f"<!-- {name}:start -->", f"<!-- {name}:end -->"
    start, end = text.find(start_mark), text.find(end_mark)
    if start == -1 and end == -1:
        return None
    if start == -1 or end < start:
        raise ValueError(f"unpaired {name} markers")
    return text[start + len(start_mark) : end].strip("\n") + "\n"


def check(path: Path, blocks: dict[str, Callable[[], str]], required: set[str]) -> bool:
    """Whether each block between the file's markers is the generated one, and
    the required ones are there; says why not. A block is built only when the
    file has it."""
    text = path.read_text()
    ok = True
    for name, build in blocks.items():
        try:
            found = marked(text, name)
        except ValueError as e:
            print(f"{path}: {e}", file=sys.stderr)
            ok = False
            continue
        if found is None:
            if name in required:
                print(f"{path}: no <!-- {name}:start --> ... end markers", file=sys.stderr)
                ok = False
            continue
        generated = build()
        if found != generated:
            print(f"{path}: the {name} block differs from the generated one:", file=sys.stderr)
            sys.stderr.write(generated)
            ok = False
    return ok


def read_log(path: Path) -> str | None:
    """A gzipped run log's text, None when it cannot be read (e.g. cut short)."""
    try:
        return gzip.decompress(path.read_bytes()).decode(errors="replace")
    except (OSError, EOFError):
        return None


def same(a: str, b: str, digits: int | None = None) -> bool:
    """Whether two numbers agree, to `digits` decimals when given."""
    if digits is not None:
        return abs(float(a) - float(b)) <= 0.5 * 10.0**-digits + 1e-9
    return math.isclose(float(a), float(b), rel_tol=1e-11, abs_tol=1e-12)


def bc_log_errors(row: dict[str, str], text: str) -> list[str]:
    """How a branch-and-cut row differs from what run_multicap.py makes of its
    log: cptp-solve's output and the trailer line with how the run ended."""
    ended = parse_trailer(text)
    if ended is None:
        return ["the log has no run_multicap trailer line"]
    fields = result_fields(text, *ended)
    errors = []
    for key, logged in fields.items():
        kept = row[key]
        if key == "gap_pct":  # no gap: "inf" as logged, "" in older rows
            kept, logged = ("" if v == "inf" else v for v in (kept, logged))
        if kept == logged:
            continue
        numeric = key in ("obj", "bound", "gap_pct", "time_s") and kept and logged
        if numeric and same(kept, logged, 3 if key == "time_s" else None):
            continue
        errors.append(f"{key} {row[key] or '(empty)'}, log {fields[key] or '(empty)'}")
    return errors


PW_REPORT = re.compile(
    r"PathWyse obj: +(\S+)\n +PathWyse time: +(\S+?)s?\n +PathWyse status: +(.+)"
)


def pw_log_errors(row: dict[str, str], text: str) -> list[str]:
    """How a PathWyse row differs from its log, whose report has the objective
    to 6 significant digits and the time to 2 decimals."""
    report = PW_REPORT.search(text)
    if report is None:
        return ["the log has no report"]
    obj, secs, status = report.groups()
    errors = []
    if (row["obj"] or "N/A") != "N/A" and obj != "N/A":
        if f"{float(row['obj']):.6g}" != obj:
            errors.append(f"obj {row['obj']}, log {obj}")
    elif (row["obj"] or "N/A") != obj:
        errors.append(f"obj {row['obj']}, log {obj}")
    if (row["time_s"] and secs != "N/A" and not same(row["time_s"], secs, 2)) or (
        bool(row["time_s"]) != (secs != "N/A")
    ):
        errors.append(f"time {row['time_s']}, log {secs}")
    if row["status"] != status.strip():
        errors.append(f"status {row['status']}, log {status.strip()}")
    return errors


def check_logs(logs: Path, bc: Path, pw: dict[str, Path]) -> list[str]:
    """Every difference between the logs under `logs` and the rows the table
    counts (the branch-and-cut's in a CONFIGS configuration, PathWyse's of
    its algorithm): a row without a log, a log without a row, and each field
    a row and its log disagree on."""
    configs = {v: k for k, v in CONFIGS.items()}
    expected: dict[Path, tuple[dict[str, str], bool]] = {}
    for row in read_rows(bc):
        if row["options"] in configs:
            expected[logs / configs[row["options"]] / f"{row['instance']}.log.gz"] = (row, True)
    for algo, path in pw.items():
        for row in read_rows(path):
            if row["algo"] == algo:
                expected[logs / algo / f"{row['instance']}.log.gz"] = (row, False)
    errors = []
    for log, (row, is_bc) in sorted(expected.items()):
        name = log.relative_to(logs)
        if not log.exists():
            errors.append(f"{name}: no log for this row")
            continue
        text = read_log(log)
        if text is None:
            errors.append(f"{name}: not a readable gzipped log")
            continue
        errors += [f"{name}: {e}" for e in (bc_log_errors if is_bc else pw_log_errors)(row, text)]
    errors += [
        f"{log.relative_to(logs)}: a log without a row"
        for log in sorted(logs.glob("*/*.log.gz"))
        if log not in expected
    ]
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--bc", type=Path, default=BENCH / "multicap-bc.csv")
    parser.add_argument("--pwdefault", type=Path, default=BENCH / "multicap-PWDefault.csv")
    parser.add_argument("--pwbucket", type=Path, default=BENCH / "multicap-PWBucket.csv")
    parser.add_argument("--cptp", type=Path, default=BENCH / "cptp.csv", help="the preprint's runs")
    parser.add_argument(
        "--check",
        nargs="+",
        metavar="FILE[=BLOCK,...]",
        help="compare each file's marked blocks with the generated ones; the named blocks "
        f"({', '.join(BLOCKS)}; default results) must be there",
    )
    parser.add_argument(
        "--check-logs",
        type=Path,
        metavar="DIR",
        help="compare the CSV rows with the run logs kept in DIR (not committed)",
    )
    args = parser.parse_args(argv)
    pw = {"PWDefault": args.pwdefault, "PWBucket": args.pwbucket}

    try:
        runs = collect(args.bc, pw)
    except ValueError as e:
        print(e, file=sys.stderr)
        return 1
    failed = False
    if args.check_logs:
        for error in check_logs(args.check_logs, args.bc, pw):
            print(error, file=sys.stderr)
            failed = True
    if args.check:
        specs = []
        for spec in args.check:  # FILE or FILE=BLOCK,...; a path may hold "=" itself
            path, names = spec.rsplit("=", 1) if "=" in spec else (spec, "results")
            required = set(names.split(","))
            if unknown := required - set(BLOCKS):
                parser.error(f"--check {spec}: no block {', '.join(sorted(unknown))}")
            specs.append((Path(path), required))
        blocks: dict[str, Callable[[], str]] = {
            "results": lambda: table(runs),
            "findings": lambda: findings(runs),
            "arxiv": lambda: arxiv(args.cptp),
        }
        try:
            for path, required in specs:
                failed |= not check(path, blocks, required)
        except ValueError as e:
            print(e, file=sys.stderr)
            return 1
    else:
        sys.stdout.write(table(runs))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
