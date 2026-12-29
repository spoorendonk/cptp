"""CLI entry point: python -m cptp <instance> [options]."""

import argparse
import codecs
import sys
from importlib import metadata

from cptp._cptp import Model, Problem
from cptp._cptp import load as _load


def _rebuild_with_endpoints(problem: Problem, source: int, target: int) -> Problem:
    """Rebuild a Problem with overridden source/target, keeping every capacity row."""
    import numpy as np

    return Problem(
        num_nodes=problem.num_nodes,
        edges=np.array(problem.graph_edges()),
        edge_costs=np.array(problem.edge_costs),
        profits=np.array(problem.profits),
        demands=problem.demand_rows,
        capacities=np.array(problem.capacities),
        source=source,
        target=target,
        name=problem.name,
    )


def _version() -> str:
    """The installed package's version, from its metadata."""
    try:
        return metadata.version("cptp")
    except metadata.PackageNotFoundError:  # run from a source tree, not installed
        return "unknown (not installed)"


def _given_options(args: argparse.Namespace) -> list[tuple[str, str]]:
    """The solver options of the arguments given; cptp-solve's defaults apply to the rest."""
    options: list[tuple[str, str]] = []
    if args.time_limit is not None:
        options.append(("time_limit", str(args.time_limit)))
    if args.threads is not None:
        options.append(("threads", str(args.threads)))
    if args.verbose:
        options.append(("output_flag", "true"))
    return options


def _print_instance(problem: Problem, size: str) -> None:
    """Print the Instance line, and store the name as the solver's log can write it."""
    escaped = problem.name.encode("ascii", "backslashreplace").decode("ascii")
    # Flushed, so that it comes before the solver's log, which the solver writes itself.
    try:
        print(f"Instance: {problem.name} {size}", flush=True)
    except UnicodeEncodeError:  # stdout cannot encode the name
        print(f"Instance: {escaped} {size}", flush=True)
    # The solver's log writes the stored name as UTF-8 bytes, past stdout's
    # encoding and error handler: store it escaped unless stdout is UTF-8.
    try:
        encoding = getattr(sys.stdout, "encoding", None) or "utf-8"  # None: stdout closed
        utf8 = codecs.lookup(encoding).name == "utf-8"
    except LookupError:
        utf8 = False
    if not utf8:
        problem.name = escaped


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="cptp",
        description="Branch-and-cut solver for the Capacitated Profitable Tour Problem",
        epilog=(
            "The instance may have m >= 1 capacity rows; a solution satisfies every row. "
            "Any other --key value pair goes to the solver as an option, the same as "
            "cptp-solve's, with the same defaults (cptp-solve --help lists them), "
            "e.g. --output_flag false, --capacity_cut_rows "
            "all|most_violated|first, --capacity_cut_surrogate true|false, --labeling_rows "
            "first|all|surrogate|vector, --labeling_join load|min, "
            "--labeling_2cycle true|false, --labeling_root walk|ng, "
            "--labeling_root_rows first|capacity|edge|both|surrogate, "
            "--rc_fixing_labeling walk|ng; "
            "an unrecognized one goes to HiGHS. "
            "Output: an Instance line, the solver's log (off with --output_flag false), "
            "then 'Tour: 0 -> ... -> 0' ('Path:' for an s-t "
            "path) and the Objective line (its fields as in cptp-solve --help, two "
            "spaces apart), or 'No feasible solution found (status: ...)'. "
            "Exit status: 0 when the solve ended with a solution (optimal, feasible or "
            "at a limit); 1 when it ended without one (the instance is infeasible or "
            "no tour is at or below the cutoff, the solve failed, or a limit or an "
            "interrupt came before any solution: the "
            "'No feasible "
            "solution found' line), or the instance or an extra argument is bad "
            "(message on stderr); 2 on a usage error of the options above."
        ),
    )
    parser.add_argument("--version", action="version", version=f"cptp {_version()}")
    parser.add_argument("instance", help="Path to instance file (.txt, .sppcc, .vrp or .tsp)")
    parser.add_argument("--source", type=int, default=None, help="Override source node")
    parser.add_argument("--target", type=int, default=None, help="Override target node")
    parser.add_argument(
        "--time_limit",
        type=float,
        default=None,
        help="Wall-clock limit in seconds, preprocessing included (default: none)",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=None,
        help="Threads for HiGHS and cptp's own parallel work "
        "(default: half the hardware threads, rounded up)",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Show the solver's log, which is the default; --output_flag false hides it",
    )

    args, extra = parser.parse_known_args(argv)

    try:
        problem = _load(args.instance)
    except Exception as e:
        print(f"Error loading instance: {e}", file=sys.stderr)
        return 1

    # Reading the name escapes its bytes that are not UTF-8. Store it so: the
    # solver's log prints the name as stored.
    problem.name = problem.name

    # Apply source/target overrides
    if args.source is not None or args.target is not None:
        src = args.source if args.source is not None else problem.source
        tgt = args.target if args.target is not None else problem.target
        problem = _rebuild_with_endpoints(problem, src, tgt)

    mode = "tour" if problem.is_tour else f"path {problem.source} -> {problem.target}"
    size = f"({problem.num_nodes} nodes, {problem.num_edges} edges, {mode})"
    _print_instance(problem, size)

    model = Model()
    model.set_problem(problem)

    options = _given_options(args)
    # Forward extra --key value pairs as solver options (unrecognized ones go to HiGHS)
    i = 0
    while i < len(extra):
        if extra[i].startswith("--") and i + 1 < len(extra):
            options.append((extra[i][2:], extra[i + 1]))
            i += 2
        else:
            print(f"Unknown argument: {extra[i]}", file=sys.stderr)
            return 1

    result = model.solve(options)

    # Print results
    if result.has_solution():
        path_str = " -> ".join(str(n) for n in result.tour)
        label = "Tour" if problem.is_tour else "Path"
        print(f"\n{label}: {path_str}")
        print(
            f"Objective: {result.objective}  Bound: {result.bound}  "
            f"Gap: {result.gap * 100:.2f}%  Time: {result.time_seconds:.2f}s  Nodes: {result.nodes}"
        )

        if result.total_cuts > 0:
            print(f"User cuts: {result.total_cuts} ({result.separation_rounds} rounds)")
            for name, stats in result.separator_stats.items():
                print(
                    f"  {name:<10} {stats.cuts_added:>6} cuts {stats.rounds_called:>6} rounds "
                    f"{stats.time_seconds:>8.3f}s"
                )

        return 0
    else:
        print(
            f"\nNo feasible solution found (status: {result.status.name}, "
            f"time: {result.time_seconds:.2f}s, nodes: {result.nodes})"
        )
        return 1


if __name__ == "__main__":
    sys.exit(main())
