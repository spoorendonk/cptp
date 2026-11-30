# cptp — Capacitated Profitable Tour Problem Solver

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/spoorendonk/cptp/blob/main/LICENSE)
[![arXiv](https://img.shields.io/badge/arXiv-2607.04497-b31b1b.svg)](https://arxiv.org/abs/2607.04497)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20844234.svg)](https://doi.org/10.5281/zenodo.20844234) <!-- docs/index.md leaves out the docs badge -->
[![Docs](https://img.shields.io/badge/docs-spoorendonk.dk%2Fcptp-0f766e.svg)](https://spoorendonk.dk/cptp/) <!-- docs badge ends -->

cptp is a branch-and-cut solver for the Capacitated Profitable Tour Problem
(CPTP), following [Jepsen et al. (2014)](https://doi.org/10.1016/j.disopt.2014.08.001):
choose which customers to visit and in what order, so that travel cost minus
collected profit is smallest and the visited customers' demand fits the
vehicle's capacity. It also solves the open variant, a path from a source to a
target, and instances with several capacity rows, every one of which a solution
must satisfy. It is a C++ library with a command-line solver and Python
bindings, on [HiGHS](https://highs.dev) as the MIP solver. An agent calling
cptp finds its entry points under [For agents](#for-agents).

The accompanying preprint is
[arXiv:2607.04497](https://arxiv.org/abs/2607.04497).

<!-- docs/index.md puts the docs site's problem figure here. -->

## Model

The tour variant has `source = target = depot (0)`. `y_i` says whether node `i`
is visited and `x_e` whether edge `e` is used; edges at the depot may take the
value 2, which allows a tour to one customer and back.

$$
\begin{aligned}
\min \quad & \sum_{e \in E} c_e x_e - \sum_{i \in V} p_i y_i \\
\text{s.t.} \quad
& \sum_{e \in \delta(i)} x_e = 2 y_i && \forall i \in V \\
& y_0 = 1 \\
& \sum_{i \in V} d^k_i y_i \le Q_k && k = 1, \dots, m \\
& \sum_{e \in \delta(S)} x_e \ge 2 y_i && \forall S \subset V \setminus \{0\}, \ \forall i \in S \\
& x_e \in \{0,1\} && \forall e \in E \setminus \delta(0) \\
& x_e \in \{0,1,2\} && \forall e \in \delta(0) \\
& y_i \in \{0,1\} && \forall i \in V
\end{aligned}
$$

`c_e` is the edge cost, `p_i` the node profit, `d^k_i` the demand of node `i` on
capacity row `k`, `Q_k` that row's capacity, and `δ(S)` the edges with one end
in `S`. The classical CPTP has m = 1. The connectivity (subtour elimination)
constraints are separated as cuts during branch-and-cut, not stated up front.
The s–t path variant visits its source and target (`y = 1` there) with degree
1 instead of 2, and allows no value 2. [Several capacity
rows](#several-capacity-rows) says which rows each component of the solver
uses.

## Capabilities

What the solver brings to HiGHS's branch-and-bound:

- **Cuts**, separated in callbacks: subtour elimination (SEC, through
  Gomory–Hu trees), rounded capacity (RCI), multistar/GLM, rounded GLM (RGLM),
  comb, and shortest-path inequalities (SPI). SPI are node-incompatibility cuts
  from all-pairs shortest-path bounds and a Held–Karp bound; they are a variant
  of the node-precedence / conflict-graph inequalities of García (2009), with
  roots in the shortest-path-bound preprocessing of Aneja et al. (1983), and the
  Held–Karp bound is the only cptp-specific element.
- **Bounds and preprocessing**: a capacity-aware labeling gives forward and
  backward bounds, and optionally all-pairs bounds; edges and nodes that cannot
  be in a solution better than the current upper bound are eliminated.
- **Domain propagation**: sweep fixing (edges and nodes the bounds rule out),
  chain fixing (implications of newly fixed edges), and reduced-cost fixing
  from the LP's reduced costs.
- **Primal heuristics**: a construction from 2–3 node seed routes with iterated
  local search (2-opt, relocate, swap, drop-add), and an LP-guided search in the
  tree on reduced graphs (LP threshold, RINS, neighbourhood).
- **Hyperplane branching** (off by default): one integer column z = a·y per
  hyperplane, linked by the row z − a·y = 0, which HiGHS branches on as on any
  other column. The hyperplanes are fixed before the solve: pairs
  (Ryan–Foster-style customer pairs), clusters (small customer groups seeded by
  row 1's demands, weighed by the demands of row 1 and each bounded row),
  demand (one for row 1 and each bounded row) and cardinality (the number of
  selected customers); `all` adds every family. A capacity row whose demands
  are not all integer gives no demand or cluster hyperplane, since z would not
  be integer there.

## Quickstart

### Build

cptp builds on Linux and macOS; Windows is not supported. It needs a C++23
compiler, CMake 3.25 or later, git, and network access at configure time: the
build clones HiGHS v1.16.0 from GitHub, patches it and uses that patched copy,
not an installed HiGHS. The first build takes a few minutes.

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCPTP_BUILD_TESTS=OFF
cmake --build build --parallel 4
```

Set `--parallel` to the cores (and memory, about 2 GB a job) you can spare.
Without `-DCPTP_BUILD_TESTS=OFF` the build also fetches Catch2 and compiles
the tests, and configure warns about the development tools it does not find.

A Release build, which is also what you get when you name no build type,
compiles cptp with `-march=native`, so its binaries are tied to the CPU they
were built on: copied to another machine, they may crash with an illegal
instruction. Build on the machine that runs them, or with
`-DCMAKE_BUILD_TYPE=RelWithDebInfo`, which leaves the flag out (and compiles
with `-O2` instead of `-O3`).

| Platform | Compiler |
|---|---|
| Linux | GCC 13 or later, inferred, not tested: it is the first with `std::format` (the preprint's runs used GCC 14.2). Clang is not tested. |
| macOS | Apple clang 21 (tested); an older one may lack C++23 library parts such as `std::jthread`. |

On macOS, the Xcode Command Line Tools (`xcode-select --install`) provide the
compiler and `brew install cmake` provides CMake; the solver needs nothing
else. The Python package also needs Python 3.10 or later, which
the Command Line Tools' `python3` (3.9) is not: `brew install python`, or let
uv provide one.

To call the solver from a C++ project, see the
[C++ reference](docs/cpp.md).

### Command line

```bash
./build/cptp-solve <instance> [--source <node>] [--target <node>] [--<option> <value> ...]
```

```console
$ ./build/cptp-solve tests/data/tiny4.txt --time_limit 30 --output_flag false
Instance: tiny4 (4 nodes, 6 edges, tour from depot 0)

Tour: 0 -> 1 -> 2 -> 0
Objective: -11  Bound: -11  Gap: 0%  Time: <seconds>s  Nodes: 1
...
$ ./build/cptp-solve tests/data/tiny4.txt --source 0 --target 3 --output_flag false
...
Path: 0 -> 1 -> 3
Objective: -13  Bound: -13  Gap: 0%  Time: <seconds>s  Nodes: 1
```

The objective is travel cost minus collected profit, so a negative one is a
gain. `--source` and `--target` turn a tour into an s–t path. The exit code is 0
when the solve ended with a solution, and 1 without one, a limit before any
solution included ([For agents](#for-agents)).

### Python

`pip install` builds the C++ core with scikit-build-core and nanobind and
installs the `cptp` package and a `cptp` command, so it needs the same
compiler, CMake, git and network access as the build above. It is a Release
build, so the wheel it makes is tied to this machine's CPU (`-march=native`,
above); `pip install . -C cmake.build-type=RelWithDebInfo` makes one that is
not:

```bash
pip install .                                            # from a clone
pip install git+https://github.com/spoorendonk/cptp      # straight from GitHub
```

```python
import numpy as np
import cptp

# From an instance file
problem = cptp.load("tests/data/tiny4.txt")
model = cptp.Model()
model.set_problem(problem)
result = model.solve([("time_limit", "60"), ("output_flag", "false")])
print(result.status, result.objective, result.tour.tolist())

# From arrays: 4 nodes, depot 0, undirected edges
edges = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
costs = np.array([10.0, 8.0, 12.0, 6.0, 7.0, 5.0])
profits = np.array([0.0, 20.0, 15.0, 10.0])
demands = np.array([0.0, 3.0, 4.0, 2.0])
result = cptp.solve(4, edges, costs, profits, demands, capacity=7.0)
print(result.objective, result.tour.tolist())  # -11.0 [0, 1, 2, 0]

# Two capacity rows: demands is (m, n) and capacity has m values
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
the Python counterpart of `cptp-solve`. The package has no `__version__` and
the command no `--version`: `importlib.metadata.version("cptp")` gives the
installed version.

## For agents

What a coding agent needs to call cptp, as a command or a library. The
repository's `AGENTS.md` is for working on cptp itself, not for using it.

| Need | Entry point |
|---|---|
| Build the CLI | `cmake -B build -DCMAKE_BUILD_TYPE=Release -DCPTP_BUILD_TESTS=OFF && cmake --build build --parallel 4`, then `./build/cptp-solve` (Linux or macOS; git and network access) |
| Install for Python | `pip install git+https://github.com/spoorendonk/cptp` (compiles the C++ core: C++23 compiler, CMake 3.25+), then `import cptp` and the `cptp` command |
| Solve a file | `./build/cptp-solve <instance> --time_limit 60 --output_flag false`, or `cptp <instance> --time_limit 60` after `pip install` |
| Options, output lines, exit status | `./build/cptp-solve --help` (on stdout), `cptp --help`, [docs/options.md](docs/options.md) |
| Solve from arrays | `cptp.solve(num_nodes, edges, edge_costs, profits, demands, capacity, ...)` |
| Solve a file in Python, any option | `model = cptp.Model(); model.set_problem(cptp.load(path)); model.solve([("time_limit", "60")])` |
| Use from C++ | `FetchContent` or `add_subdirectory`, then `target_link_libraries(app PRIVATE cptp)`; [docs/cpp.md](docs/cpp.md) has the CMake file and an example |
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
  formats](#instance-formats)).

## Instance formats

`cptp.load` and `cptp-solve` read `.vrp`, `.tsp` and `.sppcc` files as TSPLIB,
and any other file as TSPLIB when its content is, else as numeric:

- **Numeric (`.txt`)**, the native format: a first line `num_nodes num_arcs [m]`
  (m capacity rows, default 1); one line per node, `id profit demand_1 ..
  demand_m`; one line per arc, `tail head cost`; then the capacities
  `Q_1 .. Q_m` on one line; then, optionally, `source target` on one line, and
  nothing after it. The graph is undirected: an arc with tail < head gives the
  edge at its cost, and one with tail > head is read and dropped without a
  warning, so a file lists each edge either once with tail < head or both
  ways. With m = 1 the capacity line may be left
  out, for no limit, but only when the source/target line is left out too.
  [`tests/data/tiny4.txt`](https://github.com/spoorendonk/cptp/blob/main/tests/data/tiny4.txt) is a tour and
  [`tests/data/tiny4_path.txt`](https://github.com/spoorendonk/cptp/blob/main/tests/data/tiny4_path.txt) a path.
- **TSPLIB (`.vrp`, `.tsp`)**: the CVRP format, read as a tour over the
  complete graph. Node ids are 1-based in the file and 0-based in cptp, and
  each section's lines are taken in file order, whatever their ids.
  - *Profits*: a `PROFIT_SECTION` of `id profit` lines, or a
    `NODE_WEIGHT_SECTION` of n values, negated (a negative weight is a
    profit); both in one file are an error. **With neither, every profit is
    0**, so a plain CVRP file loads, but with nothing to collect its optimum is
    just the cheapest tour through the depot and at least one customer.
  - *Costs*: an `EDGE_WEIGHT_SECTION` in `EDGE_WEIGHT_FORMAT` `FULL_MATRIX`
    (the default; the part above the diagonal is used), `LOWER_DIAG_ROW` or
    `LOWER_ROW`; any other format is an error. Without that section, the
    `NODE_COORD_SECTION`, always with the Euclidean distance rounded to the
    nearest integer, whatever `EDGE_WEIGHT_TYPE` says.
  - *Demands and capacity*: `CAPACITY : Q` (an integer; reading stops at the
    first character that is not part of one, but a number that starts with an
    integer is an error when that integer, or the whole number, such as
    `1e18`, is below 0 or above 2147483647) and a `DEMAND_SECTION` of
    `id d` lines; with m rows, `CAPACITY : Q_1 .. Q_m` and
    `id d_1 .. d_m`. A file without `CAPACITY` is an error, also a `.tsp` one.
    Without `DEMAND_SECTION` every demand is 0, but with an empty one the file
    is an error. The depot's demand is set to 0.
  - *Keyword lines* (`CAPACITY : 100`, and the other TSPLIB keywords) are read
    before, between or inside the data sections (a section goes on after one),
    up to `EOF`. `DIMENSION` and `CAPACITY` are required. When a keyword comes
    twice, the last one counts. `NAME`, `DIMENSION`, `CAPACITY` and
    `EDGE_WEIGHT_FORMAT` without their colon are an error. A section name
    stands alone on its line, in capitals and with at most a colon after it
    (`DEMAND_SECTION :`); any other line that names one of the sections above
    before its first colon is an error, and so is an unknown section.
    `DISPLAY_DATA_SECTION`, `EDGE_DATA_SECTION`, `FIXED_EDGES_SECTION` and
    `TOUR_SECTION` are skipped with the lines of numbers after them.
  - *Data lines* are read to their end: `id x y`, `id profit`, `id d_1 .. d_m`,
    or weights only, as decimal numbers with white space between them (`id x y
    z` only with explicit weights). Anything else on one, a comment or a comma
    included, is an error. Elsewhere, a line whose first letter or digit (in
    ASCII) starts a number is an error when no word follows it; other text,
    such as `3 vehicles`, is ignored. A named section without data is an error
    (but for a `NODE_COORD_SECTION` beside explicit weights), and a byte order
    mark at the start of the file is ignored.
  - *Depot*: `DEPOT_SECTION`, one id a line and ended by `-1`; the last id
    before it is the depot, and without the section the first node is.
    For an s–t path, set `source` and `target` on the command line.
- **SPPCC (`.sppcc`)**: the SPPRCLIB column-generation subproblem format, read
  as the TSPLIB above, m rows included: explicit weights, and
  `NODE_WEIGHT_SECTION` for the profits.

[`benchmarks/instances/`](https://github.com/spoorendonk/cptp/tree/main/benchmarks/instances) holds the SPPRCLIB and Roberti
benchmark sets, and `multicap/` versions of them with m = 2, 5 and 10 capacity
rows (made by [`benchmarks/gen_multicap.py`](https://github.com/spoorendonk/cptp/blob/main/benchmarks/gen_multicap.py)).

## Options

Options are `--key value` pairs on `cptp-solve` and `python -m cptp`, and
`(key, value)` string pairs in `Model.solve`. **[docs/options.md](docs/options.md)
lists them with their defaults**: `cptp-solve --help` word for word, and the
defaults and tuning knobs the help leaves out. The ones most often set:

| Option | What it does |
|---|---|
| `time_limit` | Wall-clock limit in seconds, preprocessing included |
| `threads` | Threads for HiGHS and for cptp's own parallel work |
| `random_seed` | Seed for HiGHS and the heuristics |
| `output_flag` | Log to the console (`true` on `cptp-solve` and in `Model.solve`, `false` in `python -m cptp` and `cptp.solve`) |
| `cutoff` | Only tours at or below it are accepted (Infeasible if none); set it to a known optimum to prove it optimal |
| `parallel` | HiGHS's parallel tree search; `off` for a reproducible solve with more than one thread |

A key cptp does not know goes to HiGHS (`cptp-solve --highs_help` lists
HiGHS's options); presolve stays off. With more than one thread, node counts and,
among tied optima, the tour can differ between runs with the same seed;
`parallel off` or `threads 1` gives the same run every time.

## Several capacity rows

Rows are numbered k = 1..m as in the [Model](#model); the code, its log and
`--help` call row 1 "row 0". A row is *bounded* when `Q_k < 1e17`. An
unbounded row gives no capacity cuts and no reachability fixing, and no
hyperplanes unless it is row 1 (the labeling and the hyperplanes use row 1
even when it is unbounded). A row with `Q_k = 0` gives no capacity cuts
either, nor a hyperplane for k ≥ 2; reachability fixing removes its customers
of positive demand.

With m rows, each component uses by default:

| Component | Rows it uses by default | Option (default first) |
|---|---|---|
| Formulation | every row | — |
| Reachability fixing (nodes that cannot fit) | every bounded row | — |
| Primal heuristics | feasibility under every row; the LP-guided heuristic breaks ties by row 1's profit/demand | — |
| Capacity cuts (RCI, multistar/GLM, RGLM) | every bounded row, each round | `capacity_cut_rows`: `all`, `most_violated`, `first` |
| Surrogate capacity cuts (RCI, RGLM on `sum_k d^k / Q_k`) | off | `capacity_cut_surrogate`: `false`, `true` |
| Multistar/GLM also on each target's largest depot–target min-cut side connected to the target, not only the Gomory–Hu tree's smallest (any m) | off | `multistar_largest_side`: `false`, `true` |
| Cross-row lifted cover w-GLMs: per bounded row a cover over the min-cut sides and V minus the depot, lifted against every bounded row | off | `enable_xcover`: `false`, `true` |
| Labeling bounds: edge elimination, bounds propagation, reduced-cost fixing, all-pairs bounds (SPI) | row 1 | `labeling_rows`: `first`, `all`, `surrogate`, `vector` |
| Edge elimination's join of the two labeling halves | by row 1's load | `labeling_join`: `load`, `min` |
| 2-cycle elimination in the preprocessing single-row labelings (not `labeling_rows=vector`'s vector labeling) | off | `labeling_2cycle`: `false`, `true` |
| Branching hyperplanes (`demand`, `clusters`) | row 1 and every bounded row k ≥ 2, each only when its demands are all integer; clusters are seeded by row 1's demands | `branch_hyper` (default `off`) |

SEC and comb cuts use no capacity row. Bounds from row 1 alone are valid, since
a relaxation of one row is a relaxation of the intersection, but weaker than per-row
ones: `labeling_rows=all` gains mainly at m = 10, at about 1.2x the total time,
and `vector` costs 3x at m = 10, with labelings of up to 972 s. Surrogate
capacity cuts closed none of the root gap at m = 2, 5 and 10, which is why they
are off. [docs/development.md](docs/development.md#where-the-defaults-come-from)
links the measurements behind each default.

## Results

[docs/results.md](docs/results.md) has the tables. On a small smoke test of 10
instances, the branch-and-cut's time hardly changed with the number of
capacity rows, while the labeling solver PathWyse, faster at one and two rows,
slowed down with each row and was behind at ten.

**Results from before commit cf191b2 (2026-11-12) may hold wrong optima**: two
bugs could report a suboptimal solution as optimal. That covers the v0.1.0 and
v0.2.0 releases and the tables of the preprint's v1; see [the known
issues](docs/results.md#known-issues-in-earlier-results).

## Citing

Cite the paper for the result and the archived release for the code.
[`CITATION.cff`](https://github.com/spoorendonk/cptp/blob/main/CITATION.cff) carries both in machine-readable form — GitHub's
"Cite this repository" button reads it.

The paper is **arXiv:2607.04497**, <https://arxiv.org/abs/2607.04497> — a
component study of this solver: which cuts, bounds, propagation and branching
rules actually carry the branch-and-cut, measured by ablation.

```bibtex
@misc{spoorendonk2026cptp,
  title        = {An open, reproducible branch-and-cut for the capacitated
                  profitable tour problem: a component study},
  author       = {Spoorendonk, Simon},
  year         = {2026},
  eprint       = {2607.04497},
  archivePrefix= {arXiv},
  primaryClass = {math.OC},
  url          = {https://arxiv.org/abs/2607.04497}
}
```

The archived code is on Zenodo. The concept DOI
[10.5281/zenodo.20844234](https://doi.org/10.5281/zenodo.20844234) always
resolves to the latest version, and its page lists every version's own DOI.
Cite the version's DOI when reproducibility matters — it pins one tree and one
set of benchmark results. Zenodo mints it only after the release is tagged, so
the tagged files name the concept DOI. The DOIs of the earlier versions:
v0.2.0 is [10.5281/zenodo.21205088](https://doi.org/10.5281/zenodo.21205088)
and v0.1.0 is [10.5281/zenodo.20844235](https://doi.org/10.5281/zenodo.20844235).

```bibtex
@software{spoorendonk2026cptpsoftware,
  title     = {cptp: a branch-and-cut solver for the Capacitated Profitable
               Tour Problem},
  author    = {Spoorendonk, Simon},
  year      = {2026},
  version   = {0.2.0},
  doi       = {10.5281/zenodo.20844234},
  url       = {https://doi.org/10.5281/zenodo.20844234}
}
```

Cite a tag or a DOI, never `main`: the benchmark tables move with the code.

## Development

Tests, the local gate, parallel-search details, ThreadSanitizer and the
measurements behind the defaults are in [docs/development.md](docs/development.md).
Report bugs and ask questions on the
[issue tracker](https://github.com/spoorendonk/cptp/issues).
Release notes are on the [GitHub releases](https://github.com/spoorendonk/cptp/releases).

## License

MIT License — Copyright (c) 2026 Simon Spoorendonk

See [LICENSE](https://github.com/spoorendonk/cptp/blob/main/LICENSE) for the full text.
