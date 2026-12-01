# Quick reference

How to call cptp, as a command or a library, and what it prints.

```bash
# Build the CLI: ./build/cptp-solve (Linux or macOS; git and network access; see Building)
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCPTP_BUILD_TESTS=OFF
cmake --build build --parallel 4

# Install for Python: import cptp, and the cptp command (compiles the C++ core: C++23 compiler, CMake 3.25+)
pip install git+https://github.com/spoorendonk/cptp

# Solve a file (path/to/instance.txt: yours, e.g. tests/data/tiny4.txt in a clone)
./build/cptp-solve path/to/instance.txt --time_limit 60 --output_flag false
cptp path/to/instance.txt --time_limit 60

# Options, defaults, output lines, exit status (on stdout; also the Options page)
./build/cptp-solve --help
cptp --help
```

```python
import cptp

# Solve from arrays
result = cptp.solve(num_nodes, edges, edge_costs, profits, demands, capacity)

# Solve a file in Python, any option
model = cptp.Model()
model.set_problem(cptp.load("path/to/instance.txt"))
result = model.solve([("time_limit", "60")])
```

```cmake
# Use from C++: FetchContent (or add_subdirectory), then link the target; the C++ reference has the CMake file and an example
target_link_libraries(app PRIVATE cptp)
```

- **Data.** Nodes `0..n-1`, the depot node 0 unless set; undirected edges `(i, j)`; one demand row of `n` values, or `m` rows with one capacity each.
- **Output.** `Tour: 0 -> 1 -> 2 -> 0` (`Path:` for an s–t path), then `Objective: <obj>  Bound: <bound>  Gap: <percent>%  Time: <sec>s  Nodes: <count>`; the objective is travel cost minus profit, so negative is a gain.
- **`cptp-solve` contract.** Exits 0 with a solution (optimal, feasible or at a limit); 1 without one, or on bad arguments or a bad instance file.
- **`cptp` (`python -m cptp`) contract.** The same, but exits 2 on its own usage errors (argparse, e.g. `--threads abc`) and prints `No feasible solution found (status: ...)` instead of the Tour and Objective lines.
- **Python result.** `SolveResult` has `status`, `objective`, `bound`, `gap` (a fraction), `tour` (a NumPy array: a tour repeats the depot at its end, an s–t path ends at the target) and `has_solution()`, false when a limit came before any solution.
- **Reproducible runs.** `threads 1` (or `parallel off`) gives the same run every time only with `heu_lpg_budget_ms 0` (the default) and when the solve ends before its time limit.
- **An unknown option** goes to HiGHS, which skips it and prints its own error even with `--output_flag false`; the solve goes on.
- **Silent: a non-numeric value for a numeric HiGHS option** (`--mip_rel_gap abc`) is skipped without a word under `--output_flag false`.
- **Silent: an unknown `branch_hyper` mode** becomes `off`, with a warning only in the log.
- **Silent: `enable_spi true`** without `all_pairs_bounds true` adds no SPI separator.
- **Silent: a numeric-file arc with tail > head** is dropped; list each edge once with tail < head, or both ways.
- **Silent: a TSPLIB file without profits**, such as a plain CVRP one, loads with every profit 0.
- **Silent: a non-integer TSPLIB `CAPACITY`** is cut short: `100.5` reads as 100, and `1e5` as 1 (`1e18`, out of range, is rejected).

Reference: [C++](cpp.md), [Python](https://spoorendonk.dk/cptp/autoapi/cptp/index.html); all the docs as text: <https://spoorendonk.dk/cptp/llms.txt>, <https://spoorendonk.dk/cptp/llms-full.txt>.

## Instance formats

`.vrp`, `.tsp` and `.sppcc` files are read as TSPLIB, any other file as TSPLIB when its content is, else as numeric.

- **Numeric (`.txt`)**: `num_nodes num_arcs [m]`; per node `id profit d_1 .. d_m`; per arc `tail head cost`; the capacities `Q_1 .. Q_m`; optionally `source target` ([`tests/data/tiny4.txt`](https://github.com/spoorendonk/cptp/blob/main/tests/data/tiny4.txt)).
- **TSPLIB (`.vrp`, `.tsp`)**: the CVRP format over the complete graph, profits in a `PROFIT_SECTION` (or a negated `NODE_WEIGHT_SECTION`), `CAPACITY : Q_1 .. Q_m` and `DEMAND_SECTION` lines `id d_1 .. d_m`; node ids 1-based.
- **SPPCC (`.sppcc`)**: SPPRCLIB's subproblem format, read as TSPLIB with explicit weights and `NODE_WEIGHT_SECTION` profits.
- **Benchmarks**: [`benchmarks/instances/`](https://github.com/spoorendonk/cptp/tree/main/benchmarks/instances) holds SPPRCLIB, Roberti and their `multicap/` versions with m = 2, 5 and 10.

## Building

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCPTP_BUILD_TESTS=OFF   # -march=native: tied to this CPU
cmake -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo -DCPTP_BUILD_TESTS=OFF   # portable binaries
cmake --build build --parallel 4
pip install git+https://github.com/spoorendonk/cptp
pip install . -C cmake.build-type=RelWithDebInfo   # a portable wheel, from a clone
```
