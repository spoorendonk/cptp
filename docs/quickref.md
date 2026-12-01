# Quick reference

How to call cptp, as a command or a library, and what it prints.

| Need | Entry point |
|---|---|
| Build the CLI | `cmake -B build -DCMAKE_BUILD_TYPE=Release -DCPTP_BUILD_TESTS=OFF && cmake --build build --parallel 4`, then `./build/cptp-solve` (Linux or macOS; git and network access; [Building](#building)) |
| Install for Python | `pip install git+https://github.com/spoorendonk/cptp` (compiles the C++ core: C++23 compiler, CMake 3.25+), then `import cptp` and the `cptp` command |
| Solve a file | `./build/cptp-solve <instance> --time_limit 60 --output_flag false`, or `cptp <instance> --time_limit 60` after `pip install` |
| Options, output lines, exit status | `./build/cptp-solve --help` (on stdout), `cptp --help`, [Options](options.md) |
| Solve from arrays | `cptp.solve(num_nodes, edges, edge_costs, profits, demands, capacity, ...)` |
| Solve a file in Python, any option | `model = cptp.Model(); model.set_problem(cptp.load(path)); model.solve([("time_limit", "60")])` |
| Use from C++ | `FetchContent` or `add_subdirectory`, then `target_link_libraries(app PRIVATE cptp)`; [C++ reference](cpp.md) has the CMake file and an example |
| API reference | [C++](https://spoorendonk.dk/cptp/cpp.html), [Python](https://spoorendonk.dk/cptp/autoapi/cptp/index.html) |
| All the docs as text | <https://spoorendonk.dk/cptp/llms.txt>, <https://spoorendonk.dk/cptp/llms-full.txt> |

- **Data.** Nodes are `0..n-1`; a tour starts and ends at the depot, node 0
  unless set. Edges are undirected `(i, j)` pairs. Demands are one row of `n`
  values or `m` rows, with one capacity per row.
- **Result.** The objective is travel cost minus collected profit, so lower is
  better and a negative one is a gain. In Python, `SolveResult` has `status`
  (`cptp.Status.Optimal`, `Feasible`, `TimeLimit`, `Infeasible`, ...),
  `objective`, `bound`, `gap` (a fraction), `tour` (the node sequence, as a
  NumPy array; a tour repeats the depot at its end), `tour_arcs` (the edges it uses, as
  ascending indices into the problem's edges, one used twice listed once), `time_seconds`, `nodes`, `total_cuts`, `separation_rounds` and
  `separator_stats` (a dict from separator name to its `cuts_added`,
  `rounds_called` and `time_seconds`), and the methods `has_solution()` and
  `is_optimal()`. `has_solution()` is false when a limit or an interrupt came before any
  solution: `status` is then still `TimeLimit` (or `Feasible`) and `tour` is
  empty.
- **CLI output.** `cptp-solve` with `--output_flag false` prints the
  `Instance:` line, then `Tour: 0 -> 1 -> 2 -> 0` (`Path:` for an s–t path)
  and `Objective: <obj>  Bound: <bound>  Gap: <percent>%  Time: <sec>s  Nodes: <count>`,
  then statistics. A gap of at most 0.01% means optimal within HiGHS's default
  tolerance (`mip_rel_gap`). Exit status 0 means the solve ended with a
  solution: optimal, feasible or at a limit. Exit status 1 means it ended
  without one (the instance is infeasible or no tour is at or below the cutoff,
  the solve failed, or a limit or an
  interrupt came before any solution, when the `Tour:` line lists no nodes), or
  the arguments or the instance file are bad (with a message on stderr).
- **The Python command** (`cptp`, `python -m cptp`) prints the same `Tour:` (or
  `Path:`) line, and an `Objective:` line with the gap and the time rounded to
  two decimals: a `0.01%` there can be a gap above 0.01%, so it does not show
  that the solution is optimal. It prints cut statistics only when there are
  cuts, and no `Phases:`, `Propagation:` or `RC-fixing:` line. Its `Instance:`
  line says `tour` rather than `tour from depot <d>` and names no capacity
  rows, and without a solution it prints a `No feasible solution found (status: ...)` line instead of an
  empty `Tour:`. It exits 2 on a usage error of its own options, 1 on an unknown extra
  argument or a bad instance, and it defaults to 1 thread, 600 s and no log
  (`--verbose` shows it).
- **Limits and reproducibility.** Set `time_limit`: `cptp-solve` and
  `Model.solve` have none by default, `cptp.solve` and `python -m cptp` stop at
  600 s. `threads 1` (or `parallel off`) gives the same run every time, for a
  run that ends before its time limit.
- **Mistakes that pass silently.** An unknown option goes to HiGHS. A key
  HiGHS does not know is ignored with only HiGHS's `ERROR: ... is unknown`
  line in the output, and with `--output_flag false` a value HiGHS rejects
  for a key it knows (`--mip_rel_gap abc`) is ignored without a word. Check
  keys against `--help`, and values in the settings line of a logged run. An
  unknown `branch_hyper` mode becomes `off`, with a warning only in the log.
  `enable_spi true` without `all_pairs_bounds true` adds no SPI separator, and
  warns nowhere.
- **Input that loads but is not what you meant.** A numeric file lists each
  edge once with tail < head (or both ways); a line with tail > head alone is
  dropped. A TSPLIB file without profits, such as a plain CVRP one, loads with
  every profit 0. A TSPLIB `CAPACITY` in range that is not an integer is cut
  short without a warning: `100.5` is read as 100, and `1e5` as 1 ([Instance
  formats](formats.md)).

## Building

cptp builds on Linux and macOS; Windows is not supported. It needs a C++23
compiler, CMake 3.25 or later, git, and network access at configure time: the
build clones HiGHS v1.16.0 from GitHub, patches it and uses that patched copy,
not an installed HiGHS. The first build takes a few minutes; give `--parallel`
the cores (and memory, about 2 GB a job) you can spare. Without
`-DCPTP_BUILD_TESTS=OFF` the build also fetches Catch2 and compiles the tests,
and configure warns about the development tools it does not find.

A Release build, which is also what you get when you name no build type,
compiles cptp with `-march=native`, so its binaries are tied to the CPU they
were built on: copied to another machine, they may crash with an illegal
instruction. Build on the machine that runs them, or with
`-DCMAKE_BUILD_TYPE=RelWithDebInfo`, which leaves the flag out (and compiles
with `-O2` instead of `-O3`). `pip install` makes a Release build too;
`pip install . -C cmake.build-type=RelWithDebInfo` makes a wheel that is not
tied to the CPU.

| Platform | Compiler |
|---|---|
| Linux | GCC 13 or later, inferred, not tested: it is the first with `std::format` (the preprint's runs used GCC 14.2). Clang is not tested. |
| macOS | Apple clang 21 (tested); an older one may lack C++23 library parts such as `std::jthread`. |

On macOS, the Xcode Command Line Tools (`xcode-select --install`) provide the
compiler and `brew install cmake` provides CMake; the solver needs nothing
else. The Python package also needs Python 3.10 or later, which the Command
Line Tools' `python3` (3.9) is not: `brew install python`, or let uv provide
one.

## Python

```python
import numpy as np
import cptp

# From an instance file, with any option
problem = cptp.load("tests/data/tiny4.txt")
model = cptp.Model()
model.set_problem(problem)
result = model.solve([("time_limit", "60"), ("output_flag", "false")])
print(result.status, result.objective, result.tour.tolist())

# Two capacity rows: demands is (m, n) and capacity has m values
edges = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
costs = np.array([10.0, 8.0, 12.0, 6.0, 7.0, 5.0])
profits = np.array([0.0, 20.0, 15.0, 10.0])
demands = np.array([[0.0, 3.0, 4.0, 2.0], [0.0, 1.0, 3.0, 0.0]])
result = cptp.solve(4, edges, costs, profits, demands, capacity=[7.0, 3.0])
print(result.objective, result.tour.tolist())  # -1.0 [0, 1, 3, 0]
```

`cptp.solve` also takes `depot`, `source`, `target`, `time_limit`,
`num_threads` and `verbose`; any other option goes through `Model.solve`,
whose problem comes from `cptp.load` or the constructor
`cptp.Problem(num_nodes, edges, edge_costs, profits, demands, capacity,
source=0, target=0, name="")`, or with `(m, n)` demands and `capacities` for m
rows. `cptp <instance> [--<option> <value> ...]` (or `python -m cptp ...`) is
the Python counterpart of `cptp-solve`, and `cptp --version` prints the
installed version. The package has no `__version__`:
`importlib.metadata.version("cptp")` gives it.
