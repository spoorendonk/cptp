# Method

The formulation and the cuts follow
[Jepsen et al. (2014)](https://doi.org/10.1016/j.disopt.2014.08.001); the
model is on the [front page](https://spoorendonk.dk/cptp/#problem).

| Feature | Option | Default | Values |
|---|---|---|---|
| [Subtour elimination](#subtour-elimination) | `enable_sec` | `true` | bool |
| [Rounded capacity](#rounded-capacity) | `enable_rci` | `true` | bool |
| [Multistar / GLM](#multistar-glm) | `enable_multistar` | `true` | bool |
| [Multistar on largest sides](#multistar-glm) | `multistar_largest_side` | `false` | bool |
| [Rounded GLM](#rounded-glm) | `enable_rglm` | `false` | bool |
| [Comb](#comb) | `enable_comb` | `false` | bool |
| [Shortest-path inequalities](#shortest-path-inequalities) | `enable_spi` | `false` | bool |
| [Cross-row lifted cover](#cross-row-lifted-cover) | `enable_xcover` | `false` | bool |
| [Labeling bounds](#labeling-bounds) | `labeling_elim_bounds` | `true` | bool |
| [All-pairs bounds](#labeling-bounds) | `all_pairs_bounds` | `false` | bool |
| [2-cycle elimination](#labeling-bounds) | `labeling_2cycle` | `false` | bool |
| [Edge elimination](#elimination) | `edge_elimination` | `true` | bool |
| [Node elimination](#elimination) | `edge_elimination_nodes` | `true` | bool |
| [Join of labeling halves](#elimination) | `labeling_join` | `load` | `load`, `min` |
| [Sweep and chain fixing](#sweep-and-chain-fixing) | `bounds_propagation` | `true` | bool |
| [Reduced-cost fixing](#reduced-cost-fixing) | `rc_fixing` | `adaptive` | `off`, `root_only`, `on_ub_improvement`, `periodic`, `adaptive` |
| [Reduced-cost fixing to 1](#reduced-cost-fixing) | `rc_fixing_to_one` | `false` | bool |
| [Warm-start heuristic](#warm-start-heuristic) | `heu_ws` | `true` | bool |
| [LP-guided heuristic](#lp-guided-heuristic) | `heu_lpg` | `true` | bool |
| [Hyperplane branching](#hyperplane-branching) | `branch_hyper` | `off` | `off`, `pairs`, `clusters`, `demand`, `cardinality`, `all` |
| [Rows of capacity cuts](#several-capacity-rows) | `capacity_cut_rows` | `all` | `all`, `most_violated`, `first` |
| [Surrogate capacity cuts](#several-capacity-rows) | `capacity_cut_surrogate` | `false` | bool |
| [Rows of labeling bounds](#several-capacity-rows) | `labeling_rows` | `first` | `first`, `all`, `surrogate`, `vector` |

Notation, for one capacity row:

- $V'$: the customers ($V$ without the depot 0, and without the target $t$ of an s–t path); $d(S) = \sum_{i \in S} d_i$.
- $o(e)$: the end of $e \in \delta(S)$ outside $S$.
- $Q' = Q - d_0\,(-\,d_t)$: the capacity left after the terminals, which GLM-type cuts weigh 0.
- $\varepsilon$: `separation_tol` (0.1).
- $UB$: before the tree, the least of `cutoff` and the warm start's objective; in it, HiGHS's upper limit. Every test "$> UB$" below is $> UB + 10^{-6}$.

## Separation round

```text
at the 1st, (1+k)th, (1+2k)th … main-MIP separation callback, k = separation_interval (1):
    T ← Gomory–Hu tree (Gusfield) of the support graph {e : x_e > 1e-6}, rooted at the depot
    run the enabled separators on (x, y, T) in parallel
    keep each family's max_cuts_<family> (all) most violated cuts
    add the max_cuts_per_round (10; 0: all) most violated of those kept
```

## Subtour elimination

$$ x(\delta(S)) \ge \rho\, y_i, \quad i \in S \subseteq V \setminus \{0\}, \quad \rho = 1 \text{ if } t \in S \text{ (s–t path)}, \text{ else } 2 $$

```text
for each i ≠ 0 with y_i > ε:
    (S, f) ← the depot–i minimum cut in T, i ∈ S
    if ρ·y_i − f > ε: add x(δ(S)) ≥ ρ·y_i
```

Added as written or, when sparser and $t \notin S$, as
$x(E(S)) \le y(S \setminus \{i\})$ by the degree equations. Sub-MIPs separate
SEC only, at their root, with `heu_highs_submip_sec` (true).

## Rounded capacity

$$ x(\delta(S)) \ge 2k - \frac{2}{r} \sum_{i \in S} d_i (1 - y_i), \qquad k = \lceil d(S)/Q \rceil \ge 2, \quad r = d(S) \bmod Q > \varepsilon $$

```text
C ← the GH-tree cuts on the tree path from each i ∉ {0, t} with y_i > ε to the depot, each without t
for each S ∈ C and each capacity row, if the cut on S is violated by > ε:
    repeat
        while dropping some node of S raises the violation by > ε: drop one such node
        while adding some node ∉ {0, t} adjacent to S (x_e > ε) raises it by > ε: add one
    until S is unchanged
    keep the cut on S
add the max(5, ⌊n/5⌋) most violated
```

## Multistar GLM

$$ x(\delta(S)) \ge \frac{2}{Q'} \Big( \sum_{i \in S} d_i y_i + \sum_{e \in \delta(S)} d_{o(e)}\, x_e \Big) $$

```text
for each i ∉ {0, t} with y_i > ε:
    for S in {the i-side of the depot–i minimum cut in T} (∪ {i's largest side}) without t:
        for each capacity row with Q' > 0: add the GLM on S if violated by > ε
```

`multistar_largest_side` (off) adds the largest $i$-side, connected to $i$, of
any depot–$i$ minimum cut.

## Rounded GLM

$$ x(\delta(S)) \ge 2k - \frac{2}{r} \Big( \sum_{i \in S} d_i (1 - y_i) + 2\, d(V' \setminus S) - \sum_{e \in \delta(S)} d_{o(e)}\, x_e \Big) $$

with $\alpha = d(S) + 2\, d(V' \setminus S)$, $k = \lceil \alpha / Q' \rceil$
and $r = \alpha \bmod Q'$.

```text
for each i ∉ {0, t} with y_i > ε:
    S ← the i-side of the depot–i minimum cut in T, without t
    for each capacity row with Q' > 0: if k ≥ 2 and r > ε: add the RGLM on S if violated by > ε
```

## Comb

$$ x(E(H)) + \sum_{j=1}^{q} x_{u_j v_j} \le y(H) + \sum_{j=1}^{q} y_{v_j} + \frac{q-1}{2}, \qquad u_j \in H,\ v_j \notin H,\ q \ge 3 \text{ odd} $$

On an s–t path $s$ and $t$ act as one handle node: $x_{st}$ and $y_t$ are left out.

```text
for τ in (0.5, 0.3):
    H ← the nodes reached from the depot (and t) over edges with x_e > τ
    if 2 ≤ |H| < n:
        E′ ← edges {u, v}, u ∈ H, v ∉ H ∪ {t}, x_uv ≥ ε, by x_uv − y_v descending
        teeth ← greedy picks from E′ that repeat no inside node (s and t as one) and no outside node
        if |teeth| ≥ 3: drop the last tooth if |teeth| is even; add the comb if violated by > ε
```

## Shortest-path inequalities

$$ \mathrm{LB}(S) > UB \;\Longrightarrow\; \sum_{v \in S} y_v \le |S| - 1 $$

$$ \mathrm{LB}(S) = \min_{\pi} \Big[ \ell(s, \pi_1) + \textstyle\sum_{j < |S|} \ell(\pi_j, \pi_{j+1}) + \ell(\pi_{|S|}, t) \Big] + p(S)\,(+\,p_0) $$

over the orders $\pi$ of $S$, with $\ell$ the all-pairs labeling bounds; $p(S)$
($+p_0$ for a tour) returns the profits two joined segments both collect.

```text
K ← nodes v ∉ {s, t} with y_v > ε, by y descending
for each pair {i, j} ⊆ K with y_i + y_j > 1 + ε and LB({i, j}) > UB:
    C ← {i, j}; for v ∈ K: if LB({u, v}) > UB for every u ∈ C: C ← C ∪ {v}
    add Σ_{v∈C} y_v ≤ 1 if violated by > ε and new; keep {i, j} as a seed
for the spi_max_seeds (50) most violated seeds {i, j}:
    S ← {i, j}
    for v among the first spi_max_grow_candidates (40) of K, while |S| < spi_max_dp_size (15):
        if LB(S ∪ {v}) > UB: S ← S ∪ {v}
    if |S| ≥ 3:
        while |S| > 3 and LB(S ∖ {v}) > UB for some v: drop the v with the highest LB (lowest y_v on ties)
        add Σ_{v∈S} y_v ≤ |S| − 1 if violated by > ε and not implied by a cut above
```

- LB is exact Held–Karp dynamic programming, $O(2^{|S|} |S|^2)$.
- SPI need `all_pairs_bounds true`.
- A variant of García's (2009) node-incompatibility inequalities, rooted in the shortest-path bounds of Aneja et al. (1983); the Held–Karp bound is cptp's own.

## Cross-row lifted cover

$$ x(\delta(S)) \ge 2 \sum_{i \in S} w_i y_i + 2 \sum_{e \in \delta(S)} w_{o(e)}\, x_e, \qquad w = \alpha / (|C| - 1),\ w_0 = 0 $$

for a lifted cover inequality $\alpha^\top z \le |C| - 1$ valid for all
bounded rows together (not for each alone), with $z_i = y_i$ in $S$ and
$z_j = x(\delta(S) \cap \delta(j))$ outside.

```text
for S in {minimum-cut and largest sides of each i ∉ {0, t} with y_i > ε} ∪ {V′}, each without 0 and t:
    K ← nodes j ≠ 0 with z_j > 1e-9
    for each bounded row k with Q_k > 0:
        C ← nodes of K with d^k_i > 0 by (1 − z_i)/d^k_i until d^k(C) > Q_k, made minimal dropping the lowest z first
        α ← sequential lifting of K ∖ C by z descending (exact DP), each α_j = |C| − 1 minus
            the least knapsack value over the bounded rows, i.e. the largest single-row coefficient
        add the cut if violated by > ε
```

The cover heuristic is Crowder, Johnson and Padberg's.

## Labeling bounds

$$ f(v) = \min \{ c(P) - p(P) : P \text{ a walk from } s \text{ to } v,\ d(P) \le Q \} $$

```text
push (s, −p_s, d_s)
while the queue holds a live label (u, c, q):
    for each edge e = {u, v} (2-cycle: v not the label's predecessor):
        (c′, q′) ← (c + c_e − p_v, q + d_v); skip if q′ > Q
        if no label at v has cost ≤ c′ and load ≤ q′ (2-cycle: dominance respects the predecessor):
            kill the labels at v it dominates; push (v, c′, q′)
f(v) ← the least cost of a label at v
```

- Walks may repeat nodes; `labeling_2cycle` forbids $u \to v \to u$ (not in the `vector` labeling).
- $b$ is the same from $t$.
- If row 1's run passes `labeling_max_queue_pops` (10⁶) or the time limit, or
  finds a negative-cost cycle of zero demand, there is no bound and everything
  that needs one is off; a later row whose run fails is left out.
- `all_pairs_bounds` runs it from every node, giving $\ell(u, v)$; if any run fails, there is no $\ell$.

## Elimination

$$ lb_e = \min\{ f(u) + c_e + b(v),\ f(v) + c_e + b(u) \} + p_0\,[\text{tour}] $$

```text
once, if UB is finite after the warm start:
    for each edge e: if lb_e > UB: x_e ← 0
    with edge_elimination_nodes, for each customer i: if every edge at i is fixed to 0: y_i ← 0
for each bounded row k and customer v:
    if 2·dist_k(s, v) − d^k_v > Q_k (tour), or dist_k(s, v) + dist_k(t, v) − d^k_v > Q_k (path): y_v ← 0
```

- With `labeling_join load`, $lb_e$ is raised to the join of the labels at $u$ and $v$ whose loads together fit $Q$ ($+\,d_0$ for a tour).
- $\mathrm{dist}_k$ is a least-demand path (Dijkstra); that reachability test is always on.
- The best seed's UB only prunes the warm start's own local-search graph.

## Sweep and chain fixing

```text
at each propagation call:
    if UB improved:                                                            # sweep
        for each open edge e: if lb_e > UB: fix x_e = 0
        fix y_i = 0 at every node with no open edge
        mark every edge unprocessed
    for each unprocessed edge {a, i} with lower bound ≥ 1: mark it processed  # chain
        with all-pairs bounds, for each open edge {u, v}:
            if, over both orientations of each edge and both orders,
               min ℓ(0, ·) + c_ai + ℓ(·, ·) + c_uv + ℓ(·, 0) + p_0 > UB: fix x_uv = 0
        else, for each open edge {i, j} (and alike {k, a}):
            if f(a) + c_ai − p_i + c_ij + b(j) + p_0 > UB: fix x_ij = 0
    if the chain fixed an edge: fix y_i = 0 at every customer with no open edge
```

On an s–t path neither test adds $p_0$, and the all-pairs one uses $s$ at both
ends.

## Reduced-cost fixing

$$ c^\top x \ge z_{LP} - \bar c^\top x^* + \bar c^\top x \quad \text{for every } x \text{ satisfying the LP rows} $$

```text
when the strategy fires and the node LP is optimal:
    f̄, b̄ ← labelings with edge costs c̄_e and profits −c̄_{y_i}, without the 2-cycle rule
    for each open edge e: if z_LP − c̄·x* + lb̄_e > UB: fix x_e = 0    # lb̄_e from f̄, b̄ without the load join
    if rc_fixing_to_one: for each open customer i:
        L ← the same labeling bound with i's profit set to −10³⁰
        if L is finite and z_LP − c̄·x* + L > UB: fix y_i = 1
```

- `adaptive`: fires on each UB improvement; counting from its second run, stops for good after two runs in a row with under 5 fixings.
- `root_only`: on the first UB; `on_ub_improvement`: on every one; `periodic`: every `rc_fixing_interval` (100) calls.
- A hyperplane column's reduced cost is folded into the $y_i$ it sums.

## Warm-start heuristic

```text
seeds ← the max(12, threads) best routes of 0, 1 or 2 customers that fit every row
for max(12, 4·threads) starts, taking the seeds in turn (in parallel), none after the time limit:
    skip the seed if it uses an eliminated edge
    R ← LocalSearch(seed) on the edges left after elimination
    repeat 8 times, until the time limit: R′ ← LocalSearch(Kick(R)); if R′ is better: R ← R′
UB ← the best of the seeds and every R
LocalSearch(R): up to heu_ws_ls_max_iter (1000) times, make the first improving move of
    2-opt, or-opt (chains of 1–3), swap (a visited for an unvisited customer), drop, add
Kick(R): a deterministic swap kick, or a relocate kick when no swap applies
```

## LP-guided heuristic

```text
when HiGHS asks for a solution, ≥ heu_lpg_node_interval (200) nodes after the last run, with the last separated LP (x̄, ȳ):
    graphs ← the reduced graphs heu_lpg_strategy (0: all) names:
        LP threshold:  in edge order, edges with x̄_e > 0.1 or both ends active
                       (s, t, ȳ > 0.5, or an end of an edge taken before)
        RINS:          the incumbent's edges and edges with x̄_e > 0.1; LP threshold before an incumbent
        neighbourhood: edges with x̄_e > 0.3 and all edges among their ends, s and t
    for r = 1 … heu_lpg_deterministic_restarts (32), on graph r mod |graphs|,
            until heu_lpg_budget_ms have passed (0, the default: no limit, deterministic):
        order ← customers by ȳ descending (ties by profit/demand) on a graph's first restart, else shuffled
        R ← cheapest insertion in that order, then LocalSearch (1000 iterations) and 8 kicks as above
    offer the best R to HiGHS if it beats the incumbent and is within the cutoff
```

## Hyperplane branching

$$ z_h = a_h^\top y, \qquad z_h \in \mathbb{Z} $$

```text
for each hyperplane a_h of the chosen families: add an integer column z_h and the row z_h − a_h·y = 0
HiGHS branches on z_h as on any column: z_h ≤ ⌊z̄_h⌋ or z_h ≥ ⌈z̄_h⌉
```

Every family ranges over the nodes other than $s$ ($t$ included).

- `pairs`: each node $i$ with its nearest neighbour $j$, $a = e_i + e_j$, unless $i$ or $j$ is already paired.
- `clusters`: groups of up to 4 nearest nodes seeded by descending demand, $a_i = d_i$ in the group.
- `demand`: $a_i = d_i$. `cardinality`: $a_i = 1$. `all`: every family.
- Duplicates and one-term hyperplanes get no column.

## Several capacity rows

Rows are numbered $k = 1, \dots, m$ as in the model; the code, its log and
`--help` call row 1 "row 0". A row is *bounded* when $Q_k < 10^{17}$.

| Component | Rows (default, then the options) |
|---|---|
| Heuristics' feasibility | every row |
| Formulation, reachability test, cross-row lifted cover | every bounded row |
| Rounded capacity, multistar, rounded GLM | every bounded row with $Q_k > 0$; `most_violated`: per set the most violated row's cut; `first`: row 1. `capacity_cut_surrogate` adds the surrogate row $\sum_k d^k / Q_k$ over those rows, when two or more, to RCI and RGLM |
| Labeling: elimination, propagation, RC fixing, SPI | row 1; `all`: the maximum over row 1 and each bounded row; `surrogate`: row 1 and the surrogate row; `vector`: the maximum of row 1 and one labeling with a load per bounded row |
| Join of labeling halves, LP-guided tie-break, cluster seeds | row 1 |
| Demand and cluster hyperplanes | row 1 and each bounded row with $Q_k > 0$, each only when its demands off $s$ are integer |
| Subtour elimination, comb | none |
