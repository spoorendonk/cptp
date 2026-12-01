# Method

What the solver brings to HiGHS's branch-and-bound. The formulation and the
cuts follow [Jepsen et al. (2014)](https://doi.org/10.1016/j.disopt.2014.08.001);
the model is on the [front page](https://spoorendonk.dk/cptp/#problem).

- **Cuts**, separated in callbacks: subtour elimination (SEC, through
  Gomory–Hu trees), rounded capacity (RCI), multistar/GLM, rounded GLM (RGLM),
  comb, and shortest-path inequalities (SPI). SPI are node-incompatibility cuts
  from all-pairs shortest-path bounds and a Held–Karp bound; they are a variant
  of the node-precedence / conflict-graph inequalities of García (2009), with
  roots in the shortest-path-bound preprocessing of Aneja et al. (1983), and the
  Held–Karp bound is the only cptp-specific element. SPI need
  `all_pairs_bounds true` beside `enable_spi true`.
- **Bounds and preprocessing**: a capacity-aware labeling gives forward and
  backward bounds, and optionally all-pairs bounds; edges and nodes that cannot
  be in a solution better than the current upper bound are eliminated.
- **Domain propagation**: sweep fixing (edges and nodes the bounds rule out),
  chain fixing (implications of newly fixed edges), and reduced-cost fixing
  from the LP's reduced costs.
- **Primal heuristics**: a construction from 2–3 node seed routes with iterated
  local search (2-opt, relocate, swap, drop-add), and an LP-guided search in the
  tree on reduced graphs (LP threshold, RINS, neighbourhood).
- **Hyperplane branching** (off by default, `branch_hyper`): one integer column
  z = a·y per hyperplane, linked by the row z − a·y = 0, which HiGHS branches
  on as on any other column. The hyperplanes are fixed before the solve: pairs
  (Ryan–Foster-style customer pairs), clusters (small customer groups seeded by
  row 1's demands, weighed by the demands of row 1 and each bounded row),
  demand (one for row 1 and each bounded row) and cardinality (the number of
  selected customers); `all` adds every family. A capacity row whose demands
  are not all integer gives no demand or cluster hyperplane, since z would not
  be integer there.

## Several capacity rows

Rows are numbered k = 1..m as in the [model](https://spoorendonk.dk/cptp/#problem); the code, its log and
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
are off.
