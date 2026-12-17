# Quick reference

How to call cptp, as a command or a library, and what it prints.

## Terminal

```bash
# Build the CLI, ./build/cptp-solve, tied to this CPU, from a clone
git clone https://github.com/spoorendonk/cptp && cd cptp
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCPTP_BUILD_TESTS=OFF
# or, portable:
#   cmake -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCPTP_BUILD_TESTS=OFF
cmake --build build --parallel 4

# Install for Python: import cptp, and the cptp command
pip install git+https://github.com/spoorendonk/cptp
# or a portable .whl for another machine, from a clone
pip wheel . -C cmake.build-type=RelWithDebInfo

# Solve a file (path/to/instance.txt: yours, e.g. tests/data/tiny4.txt in a clone)
./build/cptp-solve path/to/instance.txt --time_limit 60 --output_flag false
cptp path/to/instance.txt --time_limit 60

# Every option and default, output lines, exit status (on stdout; also the Options page)
./build/cptp-solve --help
# The Python command's own flags
cptp --help
```

- **Output.** `Tour: 0 -> 1 -> 2 -> 0` (`Path:` for an s–t path), then `Objective: <obj>  Bound: <bound>  Gap: <percent>%  Time: <sec>s  Nodes: <count>`; the objective is travel cost minus profit, so negative is a gain.
- **`cptp-solve` exits** 0 with a solution (optimal, feasible or at a limit); 1 without one, or on bad arguments or a bad instance file.
- **`cptp` (`python -m cptp`) exits** the same, but 2 on its own usage errors (argparse), and prints `No feasible solution found (status: ...)` instead of the Tour and Objective lines.

## Python

```python
import cptp

# Solve from arrays
result = cptp.solve(num_nodes, edges, edge_costs, profits, demands, capacity)

# Solve a file in Python, any option
model = cptp.Model()
model.set_problem(cptp.load("path/to/instance.txt"))
result = model.solve([("time_limit", "60")])

# Edge resource rows: sum_e l_e x_e + sum_i a_i y_i <= L, one call per row, on a
# model built with its setters (set_graph, ...), not with set_problem
model.add_edge_resource(edge_amounts, limit, node_amounts)  # node_amounts optional
# or in solve: l (R, edges), lim (R,), a (R, n)
rows = dict(edge_amounts=l, edge_limits=lim, edge_node_amounts=a)
result = cptp.solve(num_nodes, edges, edge_costs, profits, demands, capacity, **rows)
```

`Problem` gives them back as `num_edge_rows`, `edge_amounts`, `edge_node_amounts` and `edge_limits`; the model is in [edge resource rows](method.md#edge-resource-rows).

## C++

Link the target `cptp`: the [C++ reference](cpp.md#using-it-from-cmake) has the CMake file and an example. Edge resource rows: `Model::add_edge_resource(edge_amounts, limit, node_amounts = {})`, or `EdgeResourceRow`s in `Problem::build`.

Reference: [C++](cpp.md), [Python](https://spoorendonk.dk/cptp/autoapi/cptp/index.html); all the docs as text: <https://spoorendonk.dk/cptp/llms.txt>, <https://spoorendonk.dk/cptp/llms-full.txt>.

## Instance formats

`.vrp`, `.tsp` and `.sppcc` files are read as TSPLIB, any other file as TSPLIB when its content is, else as numeric.

- **Numeric (`.txt`)**: `num_nodes num_arcs [m]`; per node `id profit d_1 .. d_m`; per arc `tail head cost`; the capacities `Q_1 .. Q_m`; optionally `source target` ([`tests/data/tiny4.txt`](https://github.com/spoorendonk/cptp/blob/main/tests/data/tiny4.txt)).
- **TSPLIB (`.vrp`, `.tsp`)**: the CVRP format over the complete graph, profits in a `PROFIT_SECTION` (or a negated `NODE_WEIGHT_SECTION`), `CAPACITY : Q_1 .. Q_m` and `DEMAND_SECTION` lines `id d_1 .. d_m`; node ids 1-based. The distances are an `EDGE_WEIGHT_SECTION`, or computed from a `NODE_COORD_SECTION` as TSPLIB 95 defines its `EDGE_WEIGHT_TYPE`, rounding included: `EUC_2D` (also when the type is absent), `CEIL_2D`, `MAN_2D`, `MAX_2D`, `ATT` and `GEO` from lines `id x y`, `EUC_3D`, `MAN_3D` and `MAX_3D` from lines `id x y z`. `GEO` reads DDD.MM with the degrees truncated, as in the TSPLIB FAQ. Any other type (`XRAY1`, `XRAY2`, `SPECIAL`, ...), a line with the other number of coordinates, and a distance that overflows to infinity are errors. [Edge resource rows](method.md#edge-resource-rows) take:
  - `EDGE_LIMIT : L_1 .. L_R`: the R rows' limits, each a number >= 0 (1e17 or more is no limit).
  - `EDGE_RESOURCE_SECTION`: per row either `r SCALE f`, the amounts f times the distance, or lines `r i j l`, edge {i, j}'s amount, every edge not listed 0. Every row needs a line: `r SCALE 0` for a row of node amounts only.
  - `NODE_AMOUNT_SECTION`, optional: lines `id a^1 .. a^R`, one per node in order, the depot's amount counted too.
  - `TRAVEL_COST_SCALE : c`, optional: the travel cost is c times the distance, 1 by default; `SCALE` amounts are of the distance before it.
  - Such a file may leave out `CAPACITY` when it has no `DEMAND_SECTION`: it gets one zero-demand row with no limit.
- **OPLib (`.oplib`)**: [OPLib](https://github.com/bcamath-ds/OPLib)'s orienteering files, read as TSPLIB: those with coordinates of a type above (OPLib's are `EUC_2D`, `ATT`, `GEO` and `CEIL_2D`) or explicit weights in a format the TSPLIB reader takes. `COST_LIMIT : L` is `EDGE_LIMIT : L` with `1 SCALE 1` and a travel cost of 0 (unless `TRAVEL_COST_SCALE` says otherwise), so the objective is minus the score; `NODE_SCORE_SECTION` is read as `PROFIT_SECTION`, its ids 1..n in order. `COST_LIMIT` with `EDGE_LIMIT` or an `EDGE_RESOURCE_SECTION` is an error. `CPTP_OPLIB=1 uv run pytest tests/python/test_oplib.py` downloads eight of them (`ATT` and `GEO` among them) and checks their published optima.
- **SPPCC (`.sppcc`)**: SPPRCLIB's subproblem format, read as TSPLIB with explicit weights and `NODE_WEIGHT_SECTION` profits.
- **Benchmarks**: SPPRCLIB and Roberti Set 3, with their reference optima (`optimal.csv`), come from [rcspp-dataset](https://github.com/spoorendonk/rcspp-dataset): `benchmarks/fetch_instances.sh` downloads them at a pinned ref to `benchmarks/instances/spprclib/` and `roberti/`, and configuring the tests runs it. Their versions with m = 2, 5 and 10 are generated here and committed, in [`benchmarks/instances/multicap/`](https://github.com/spoorendonk/cptp/tree/main/benchmarks/instances/multicap).
- **Drone data collection**: the instances of Betti Sorbelli et al. ([JCSS 2024](https://doi.org/10.1016/j.jcss.2023.103475)), downloaded, not committed: `python benchmarks/convert_drone.py --energy 2.5 --storage 2` writes their 8 x 13 instances for E = 2.5 MJ and S = 2 GB, and a `manifest.csv`, to `benchmarks/instances/drone/E2.5-S2/`, the energy as one edge row and the data as a capacity row; its docstring has the rounding rule and which instances are exact. `CPTP_DRONE=1 uv run --with highspy pytest tests/python/test_drone.py` downloads them and checks the n = 10 optima against a compact MIP.
- **Drone survey**: `python benchmarks/gen_survey.py` generates 672 drone survey instances, a battery, a storage and 0 to 10 exposure areas (edge rows) varied one at a time, to `benchmarks/instances/survey/` (not committed; its manifest and a smoke subset are in `benchmarks/instances/survey-smoke/`, and `--check` compares them); its docstring has the design. `uv run python benchmarks/survey_table.py run` solves them and `table` reports how often each row binds.
