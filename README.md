<p align="center"><picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/logo-dark.svg">
  <img src="docs/figures/logo-light.svg" alt="" height="72">
</picture></p>

# cptp

[![Docs](https://img.shields.io/badge/docs-spoorendonk.dk%2Fcptp-0f766e.svg)](https://spoorendonk.dk/cptp/)
[![arXiv](https://img.shields.io/badge/arXiv-2607.04497-b31b1b.svg)](https://arxiv.org/abs/2607.04497)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20844234.svg)](https://doi.org/10.5281/zenodo.20844234)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/spoorendonk/cptp/blob/main/LICENSE)

<!-- docs:start -->
cptp solves the Capacitated Profitable Tour Problem, its s–t path variant and
instances with several capacity rows by branch-and-cut on [HiGHS](https://highs.dev),
following [Jepsen et al. (2014)](https://doi.org/10.1016/j.disopt.2014.08.001).
It is a C++ library with a command-line solver and Python bindings, and
accompanies the preprint [arXiv:2607.04497](https://arxiv.org/abs/2607.04497).

<!-- figure:start -->
<p align="center"><picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/tour-dark.svg">
  <img src="docs/figures/tour-light.svg" alt="Customers around a depot, sized by profit; the optimal tour visits a group of them to one side." width="420">
</picture><br>
<em>The optimal tour of E-n76-k7_a: of 75 customers, it visits the 11 worth their travel cost within the capacity.</em></p>
<!-- figure:end -->

## Problem

Choose which customers to visit, and in what order, to minimise travel cost minus collected profit within the vehicle's capacity; the tour starts and ends at depot 0.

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

- `x_e`: edge `e` used (a depot edge twice: out to one customer and back); `y_i`: node `i` visited.
- `c_e`: edge cost; `p_i`: node profit; `d^k_i`: demand of `i` on capacity row `k`; `Q_k`: its capacity; `δ(S)`: the edges with one end in `S`.
- The classical CPTP has m = 1. The s–t path variant gives source and target degree 1 and uses no edge twice.

## Method

1. **Formulation.** The model above goes to HiGHS without its connectivity constraints, which are separated as cuts.
2. **Cuts** in HiGHS's callbacks, as in Jepsen et al.: subtour elimination (Gomory–Hu trees), comb, and per capacity row rounded capacity, multistar/GLM and rounded GLM.
   Also shortest-path inequalities after García (2009), with our own Held–Karp bound. Comb, rounded GLM and shortest-path inequalities are off by default.
3. **Bounds.** A capacity-aware labeling bounds paths from the source and to the target; edges and nodes that cannot beat the incumbent are eliminated.
4. **Propagation** in the tree: sweep, chain and reduced-cost fixing.
5. **Primal heuristics**: construction and iterated local search before the solve, and an LP-guided search on reduced graphs in the tree.
6. **Hyperplane branching** (optional): integer columns z = a·y that HiGHS branches on.

Details, and the capacity rows each step uses: [Method](docs/method.md).

## Results

<!-- results:start -->
| m | Branch-and-cut, 1 thread | Branch-and-cut, 8 threads | PathWyse `PWDefault` | PathWyse `PWBucket` |
|---|---|---|---|---|
| 1 | 9, 27.0 s | 9, 17.0 s | 9, 4.4 s | 9, 3.0 s |
| 2 | 9, 25.9 s | 10, 18.4 s | 9, 8.6 s | 10, 6.4 s |
| 5 | 9, 28.4 s | 10, 20.8 s | 9, 18.0 s | 8, 29.1 s |
| 10 | 9, 28.7 s | 9, 20.3 s | 7, 38.6 s | 5, 56.5 s |
<!-- results:end -->

- **Setup:** instances solved of 10 (SPPRCLIB and Roberti Set 3 bases with m capacity rows) within 600 s, and the shifted geometric mean time (shift 1 s); AMD Ryzen 9 3950X; the labeling solver PathWyse 1.1.0 on two threads.
- **Claim:** the branch-and-cut's time hardly moves with m; labeling, faster at m = 1 and 2, slows down with each row and is behind at m = 10.
- **Caveat:** v0.1.0, v0.2.0 and the preprint's first version may report a suboptimal tour or s–t path as optimal ([known issues](docs/results.md#known-issues)).

## Usage

```bash
pip install git+https://github.com/spoorendonk/cptp    # Python package and cptp command
git clone https://github.com/spoorendonk/cptp && cd cptp
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCPTP_BUILD_TESTS=OFF
cmake --build build --parallel 4                       # C++ library and ./build/cptp-solve
```

Both compile the C++ core on Linux or macOS: a C++23 compiler, CMake 3.25+, git and network access ([Building](docs/quickref.md#building)).

### Command line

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

`--source` and `--target` turn a tour into an s–t path.

### Python

```python
import numpy as np
import cptp

# 4 nodes, depot 0, undirected edges
edges = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
costs = np.array([10.0, 8.0, 12.0, 6.0, 7.0, 5.0])
profits = np.array([0.0, 20.0, 15.0, 10.0])
demands = np.array([0.0, 3.0, 4.0, 2.0])
result = cptp.solve(4, edges, costs, profits, demands, capacity=7.0)
print(result.objective, result.tour.tolist())  # -11.0 [0, 1, 2, 0]
```

### C++

```cmake
set(CMAKE_CXX_STANDARD 23)                     # cptp's headers need it
set(CPTP_BUILD_TESTS OFF CACHE BOOL "" FORCE)  # else it fetches Catch2
include(FetchContent)
FetchContent_Declare(cptp
    GIT_REPOSITORY https://github.com/spoorendonk/cptp.git
    GIT_TAG        v0.2.0)
FetchContent_MakeAvailable(cptp)
add_executable(app main.cpp)
target_link_libraries(app PRIVATE cptp)
```

More: [quick reference](docs/quickref.md) (instance formats included), [options](docs/options.md), [C++ reference](docs/cpp.md); working on cptp: [DEVELOPMENT.md](https://github.com/spoorendonk/cptp/blob/main/DEVELOPMENT.md).

## Citing

Cite the paper for the method and the archived release for the code:

```bibtex
@misc{spoorendonk2026cptp,
  title        = {An open, reproducible branch-and-cut for the capacitated profitable tour problem: a component study},
  author       = {Spoorendonk, Simon},
  year         = {2026},
  eprint       = {2607.04497},
  archivePrefix= {arXiv},
  primaryClass = {math.OC},
  url          = {https://arxiv.org/abs/2607.04497}
}

@software{spoorendonk2026cptpsoftware,
  title     = {cptp: a branch-and-cut solver for the Capacitated Profitable Tour Problem},
  author    = {Spoorendonk, Simon},
  year      = {2026},
  version   = {0.2.0},
  doi       = {10.5281/zenodo.20844234},
  url       = {https://doi.org/10.5281/zenodo.20844234}
}
```

- The concept DOI resolves to the latest release; its Zenodo page lists each version's own DOI.
- GitHub's *Cite this repository* reads [`CITATION.cff`](https://github.com/spoorendonk/cptp/blob/main/CITATION.cff).

## License

MIT. See [LICENSE](https://github.com/spoorendonk/cptp/blob/main/LICENSE).
