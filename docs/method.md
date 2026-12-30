# Method

The formulation and the cuts follow
[Jepsen et al. (2014)](https://doi.org/10.1016/j.disopt.2014.08.001); the
model is on the [front page](https://spoorendonk.dk/cptp/#problem). The
algorithms show each method's core and leave out guards, tolerances, caps and
bookkeeping, which are in the source.

| Feature | Option | Default | Values |
|---|---|---|---|
| [Subtour elimination](#subtour-elimination) | `enable_sec` | `true` | bool |
| [Rounded capacity](#rounded-capacity) | `enable_rci` | `true` | bool |
| [Multistar / GLM](#multistar-glm) | `enable_multistar` | `true` | bool |
| [Multistar on largest sides](#multistar-glm) | `multistar_largest_side` | `true` | bool |
| [Cut-off components in largest sides](#multistar-glm) | `multistar_side_components` | `false` | bool |
| [Rounded GLM](#rounded-glm) | `enable_rglm` | `false` | bool |
| [Comb](#comb) | `enable_comb` | `false` | bool |
| [Shortest-path inequalities](#shortest-path-inequalities) | `enable_spi` | `false` | bool |
| [Cycle cover](#cycle-cover) | `enable_cycle_cover` | `false` | bool |
| [Path inequalities](#path-inequalities) | `enable_path_ineq` | `false` | bool |
| [Labeling bounds](#labeling-bounds) | `labeling_elim_bounds` | `true` | bool |
| [All-pairs bounds](#labeling-bounds) | `all_pairs_bounds` | `false` | bool |
| [2-cycle elimination](#labeling-bounds) | `labeling_2cycle` | `false` | bool |
| [Root labeling](#ng-path-bounds-at-the-root) | `labeling_root` | `ng` | `walk`, `ng` |
| [Rows of root ng-paths](#rows-the-ng-paths-carry) | `labeling_root_rows` | `edge` | `first`, `capacity`, `edge`, `both`, `surrogate` |
| [Edge elimination](#elimination) | `edge_elimination` | `true` | bool |
| [Node elimination](#elimination) | `edge_elimination_nodes` | `true` | bool |
| [Join of labeling halves](#elimination) | `labeling_join` | `load` | `load`, `min` |
| [Sweep and chain fixing](#sweep-and-chain-fixing) | `bounds_propagation` | `true` | bool |
| [Reduced-cost fixing](#reduced-cost-fixing) | `rc_fixing` | `adaptive` | `off`, `root_only`, `on_ub_improvement`, `periodic`, `adaptive` |
| [Reduced-cost fixing to 1](#reduced-cost-fixing) | `rc_fixing_to_one` | `false` | bool |
| [Labeling of reduced-cost fixing](#ng-path-bounds-in-the-tree) | `rc_fixing_labeling` | `walk` | `walk`, `ng` |
| [Warm-start heuristic](#warm-start-heuristic) | `heu_ws` | `true` | bool |
| [LP-guided heuristic](#lp-guided-heuristic) | `heu_lpg` | `true` | bool |
| [Hyperplane branching](#hyperplane-branching) | `branch_hyper` | `off` | `off`, `pairs`, `clusters`, `demand`, `cardinality`, `all` |
| [Rows of capacity cuts](#several-capacity-rows) | `capacity_cut_rows` | `all` | `all`, `most_violated`, `first` |
| [Surrogate capacity cuts](#several-capacity-rows) | `capacity_cut_surrogate` | `false` | bool |
| [Capacity cuts of edge rows](#edge-rows-as-capacity-rows) | `capacity_cut_edge_rows` | `false` | bool |
| [Rows of labeling bounds](#several-capacity-rows) | `labeling_rows` | `first` | `first`, `all`, `surrogate`, `vector` |

Notation, for one capacity row:

- $V'$: the customers ($V$ without the depot 0, and without the target $t$ of an s–t path); $d(S) = \sum_{i \in S} d_i$.
- $o(e)$: the end of $e \in \delta(S)$ outside $S$.
- $Q' = Q - d_0\,(-\,d_t)$: the capacity left after the terminals, which GLM-type cuts weigh 0.
- $\varepsilon$: `separation_tol` (0.1).
- $UB$: before the tree, the least of `cutoff` and the warm start's objective; in it, HiGHS's upper limit. Every test "$> UB$" below is $> UB + 10^{-6}$.

## Separation round

```{pcode}
\begin{algorithm}
\caption{Separation round}
\begin{algorithmic}
\For{every $k$th main-MIP separation callback, from the first}
  \State $T \gets$ Gomory–Hu tree (Gusfield) of the support graph $\{e : x_e > 10^{-6}\}$, rooted at the depot
  \State run the enabled separators on $(x, y, T)$ in parallel
  \State keep each family's $N_f$ most violated cuts, then add the $N$ most violated of those
\EndFor
\end{algorithmic}
\end{algorithm}
```

$k$: `separation_interval` (1); $N_f$: `max_cuts_<family>` (all); $N$: `max_cuts_per_round` (10; 0: all).

## Subtour elimination

$$ x(\delta(S)) \ge \rho\, y_i, \quad i \in S \subseteq V \setminus \{0\}, \quad \rho = 1 \text{ if } t \in S \text{ (s–t path)}, \text{ else } 2 $$

```{pcode}
\begin{algorithm}
\caption{Subtour elimination}
\begin{algorithmic}
\For{each $i \ne 0$ with $y_i > \varepsilon$}
  \State $(S, f) \gets$ the depot–$i$ minimum cut in $T$, $i \in S$
  \State add $x(\delta(S)) \ge \rho\, y_i$ if $\rho\, y_i - f > \varepsilon$
\EndFor
\end{algorithmic}
\end{algorithm}
```

Added as written or, when sparser and $t \notin S$, as
$x(E(S)) \le y(S \setminus \{i\})$ by the degree equations. Sub-MIPs separate
SEC only, at their root, with `heu_highs_submip_sec` (true).

## Rounded capacity

$$ x(\delta(S)) \ge 2k - \frac{2}{r} \sum_{i \in S} d_i (1 - y_i), \qquad k = \lceil d(S)/Q \rceil \ge 2, \quad r = d(S) \bmod Q > \varepsilon $$

```{pcode}
\begin{algorithm}
\caption{Rounded capacity}
\begin{algorithmic}
\State $C \gets$ the GH-tree cuts on the tree path from each $i \notin \{0, t\}$ with $y_i > \varepsilon$ to the depot, each without $t$
\For{each $S \in C$ and each capacity row whose cut on $S$ is violated by $> \varepsilon$}
  \Repeat
    \State drop nodes of $S$, one at a time, while one raises the violation by $> \varepsilon$
    \State add nodes $\notin \{0, t\}$ adjacent to $S$ ($x_e > \varepsilon$), one at a time, while one raises it by $> \varepsilon$
  \Until{$S$ is unchanged}
  \State keep the cut on $S$
\EndFor
\State add the $\max(5, \lfloor n/5 \rfloor)$ most violated
\end{algorithmic}
\end{algorithm}
```

## Multistar GLM

$$ x(\delta(S)) \ge \frac{2}{Q'} \Big( \sum_{i \in S} d_i y_i + \sum_{e \in \delta(S)} d_{o(e)}\, x_e \Big) $$

```{pcode}
\begin{algorithm}
\caption{Multistar GLM}
\begin{algorithmic}
\For{each $i \notin \{0, t\}$ with $y_i > \varepsilon$, each side $S$ of $i$ and each capacity row with $Q' > 0$}
  \State add the GLM on $S$ if violated by $> \varepsilon$
\EndFor
\end{algorithmic}
\end{algorithm}
```

- The sides of $i$, each without $t$: the $i$-side of the depot–$i$ minimum cut in $T$.
- With `multistar_largest_side` (on), also the largest $i$-side, connected to $i$, of any depot–$i$ cut that is minimum up to rounding.
- With `multistar_side_components` (off) too, that largest side also takes in the components of the support graph without the depot or $i$; nodes without support edges stay out.

## Rounded GLM

$$ x(\delta(S)) \ge 2k - \frac{2}{r} \Big( \sum_{i \in S} d_i (1 - y_i) + 2\, d(V' \setminus S) - \sum_{e \in \delta(S)} d_{o(e)}\, x_e \Big) $$

with $\alpha = d(S) + 2\, d(V' \setminus S)$, $k = \lceil \alpha / Q' \rceil$
and $r = \alpha \bmod Q'$.

```{pcode}
\begin{algorithm}
\caption{Rounded GLM}
\begin{algorithmic}
\For{each $i \notin \{0, t\}$ with $y_i > \varepsilon$}
  \State $S \gets$ the $i$-side of the depot–$i$ minimum cut in $T$, without $t$
  \For{each capacity row with $Q' > 0$, $k \ge 2$ and $r > \varepsilon$}
    \State add the RGLM on $S$ if violated by $> \varepsilon$
  \EndFor
\EndFor
\end{algorithmic}
\end{algorithm}
```

## Comb

$$ x(E(H)) + \sum_{j=1}^{q} x(e_j) - y(H) \le \frac{q-1}{2}, \qquad e_1, \dots, e_q \in \delta(H) \text{ node-disjoint}, \quad q \ge 3 \text{ odd} $$

- A handle $H$ and $q$ teeth, each a single edge with one end in $H$.
- Separated by the extended Padberg–Hong odd-component heuristic of
  [Kobeaga, Merino and Lozano (2024)](https://arxiv.org/abs/2011.02743).
- On an s–t path, $s$ and $t$ merge into one node: the edge $\{s, t\}$ drops
  out, and $\{s, v\}$ and $\{v, t\}$ become one edge with $x_{sv} + x_{vt}$.

```{pcode}
\begin{algorithm}
\caption{Comb}
\begin{algorithmic}
\State $G \gets$ the support graph: the edges with $x_e > \varepsilon$
\For{each level, and each node $v$ of it not in a component $H$ (before cleanup) found at this level}
  \State $\lambda \gets (1 - 10^{-7})\, y_v$; $H \gets$ the component of $v$ over the edges of $G$ with $10^{-7} < x_e < \lambda$
  \If{$|D(H)| \ge 3$}
    \Repeat
      \State $D \gets D(H)$; drop from $H$ each node inside $H$ that two teeth of $D$ hit
      \State add to $H$ each node outside $H$ that two teeth of $D$ with a kept inside end hit
    \Until{$H$ is unchanged, or after 10 rounds}
    \State add the comb $(H, D(H))$ if $H$ is unchanged, $|H| \ge 3$, $|D(H)| \ge 3$ is odd and the cut is violated by $> \varepsilon$
  \EndIf
\EndFor
\end{algorithmic}
\end{algorithm}
```

- Levels: the nodes on an edge of $G$ with $y_v > \varepsilon$, by $y$ descending; a new level starts where $y$ drops by $> 10^{-7}$.
- A component takes its nodes whatever their $y$; $D(H)$: the edges of $G$ in $\delta(H)$ with $x_e \ge \lambda$, the teeth.

## Shortest-path inequalities

$$ \mathrm{LB}(S) > UB \;\Longrightarrow\; \sum_{v \in S} y_v \le |S| - 1 $$

$$ \mathrm{LB}(S) = \min_{\pi} \Big[ \ell(s, \pi_1) + \textstyle\sum_{j < |S|} \ell(\pi_j, \pi_{j+1}) + \ell(\pi_{|S|}, t) \Big] + p(S)\,(+\,p_0) $$

over the orders $\pi$ of $S$, with $\ell$ the all-pairs labeling bounds; $p(S)$
($+p_0$ for a tour) returns the profits two joined segments both collect.

```{pcode}
\begin{algorithm}
\caption{Shortest-path inequalities}
\begin{algorithmic}
\State $K \gets$ nodes $v \notin \{s, t\}$ with $y_v > \varepsilon$, by $y$ descending
\For{each pair $\{i, j\} \subseteq K$ with $y_i + y_j > 1 + \varepsilon$ and $\mathrm{LB}(\{i, j\}) > UB$}
  \State $C \gets \{i, j\}$; add to $C$ each $v \in K$, in order, with $\mathrm{LB}(\{u, v\}) > UB$ for every $u \in C$
  \State add $\sum_{v \in C} y_v \le 1$ if violated by $> \varepsilon$ and new; keep $\{i, j\}$ as a seed
\EndFor
\For{the $N_{seed}$ most violated seeds $\{i, j\}$}
  \State $S \gets \{i, j\}$; add to $S$ each of the first $N_{grow}$ nodes $v$ of $K$ with $\mathrm{LB}(S \cup \{v\}) > UB$, while $|S| < N_{DP}$
  \If{$|S| \ge 3$}
    \State while $|S| > 3$ and some $\mathrm{LB}(S \setminus \{v\}) > UB$, drop the $v$ with the highest one (lowest $y_v$ on ties)
    \State add $\sum_{v \in S} y_v \le |S| - 1$ if violated by $> \varepsilon$ and not implied by a cut above
  \EndIf
\EndFor
\end{algorithmic}
\end{algorithm}
```

$N_{seed}$: `spi_max_seeds` (50); $N_{grow}$: `spi_max_grow_candidates` (40); $N_{DP}$: `spi_max_dp_size` (15).

- LB is exact Held–Karp dynamic programming, $O(2^{|S|} |S|^2)$.
- SPI need `all_pairs_bounds true`.
- A variant of García's (2009) node-incompatibility inequalities, rooted in the shortest-path bounds of Aneja et al. (1983); the Held–Karp bound is cptp's own.

## Cycle cover

Cuts of an [edge resource row](#edge-resource-rows) $l^\top x + a^\top y \le
L$, with $\mathrm{amt}(F) = l(F) + a(V(F))$, for a path $P = (i_1, \dots,
i_k)$ off the terminals closed through them into $C$:

$$ \mathrm{amt}(C) > L \;\Longrightarrow\; x(C) - y(V(P)) \le 0 $$

- **Tour:** $C = 0, P, 0$, $k \ge 2$. When the 2-node tour $0 - i_1 - 0$ or $0 - i_k - 0$ fits the row, which the cut would cut off ($x(C) = 2$), it is $x(C) - y(V(P) \setminus \{h\}) \le 1$ instead, $h$ the node of $P$ with the largest $y_h$ other than an end whose 2-node tour fits, or no cut when there is none.
- **s–t path:** $C = s, P, t$, $k \ge 1$: the tour cut on the tour plus the edge $\{t, s\}$.
- Kobeaga, Merino and Lozano (2024, eq. 10), after Fischetti, Salazar González and Toth (1998). Only cycles through the depot: without it, the cut is a weakened subtour elimination. The 2-node tours and the s–t paths are cptp's.

## Path inequalities

For the same row and $P$, $k \ge 2$:

$$ x(P) - y(V(P) \setminus \{i_1, i_k\}) - \sum_{v \in W(P)} x_{i_k v} \le 0 $$

$$ W(P) = \{ v \notin V(P) : \mathrm{amt}(P) + l_{i_k v} - a_{i_1} + \min(\delta(v, t) + \delta(s, i_1),\, \delta(v, s) + \delta(t, i_1))\,(-\,a_0) \le L \} $$

the least amount of a route that runs $P$ and leaves $i_k$ for $v$; $\delta(u,
w)$ is the least $\mathrm{amt}(\pi)$ over $u$–$w$ paths $\pi$, both ends
counted, and $-a_0$ is for a tour. The sum runs over every edge at $i_k$, not
only the support.

- Kobeaga et al. (2024, eqs. 12–13), after Fischetti et al. (1998), with $y_{i_1} + y_{i_k}$ for their $y_1 + y_k$, which a tour that avoids $P$ violates.
- $\delta$ replaces their $d_{1 i_1} + d(P) + d_{i_k v} + d_{v 1}$, a lower bound only under the triangle inequality and without node amounts; on a complete metric graph without them, it is theirs.

```{pcode}
\begin{algorithm}
\caption{Cycle cover and path inequalities}
\begin{algorithmic}
\For{each node $i \notin \{s, t\}$ with $y_i > \varepsilon$}
  \State $P \gets (i)$; while some edge $\{u, w\}$ from $P$'s end $u$ to $w \notin P \cup \{s, t\}$ has $x > \varepsilon$, append the $w$ of the largest
  \For{each row with $L < 10^{17}$}
    \State evaluate the cut on each prefix of $P$, both ways (cycle cover: only on an s–t path)
    \State add the most violated if violated by $> \varepsilon$ and new
  \EndFor
\EndFor
\end{algorithmic}
\end{algorithm}
```

- The two families run separately, each from its own greedy paths; each computes $\delta$ once per row, before the solve.
- The separation is cptp's own heuristic: Fischetti et al. (1998), which separates both, could not be read.
- **Measured (#249, #261), path inequalities**, off against on:
  - Root node (#249): they close some of the root gap on survey and drone instances, but they end the root cut loop early and weaken a few roots under HiGHS's default root limits.
  - Full solves (#261), 48 survey and 24 drone instances, all with $n \in \{50, 100\}$, one thread, 30 s: the same instances solved, and no solve time gain beyond the run's noise. Where they cut little (drone E10) they cost a little time.
  - So they stay off. Cycle cover is not measured yet and stays off.

## Labeling bounds

$$ f(v) = \min \{ c(P) - p(P) : P \text{ a walk from } s \text{ to } v,\ d(P) \le Q \} $$

```{pcode}
\begin{algorithm}
\caption{Labeling bounds}
\begin{algorithmic}
\State push $(s, -p_s, d_s)$
\While{the queue holds a live label $(u, c, q)$}
  \For{each edge $e = \{u, v\}$ (2-cycle: $v$ not the label's predecessor)}
    \State $(c', q') \gets (c + c_e - p_v,\ q + d_v)$; skip if $q' > Q$
    \State unless a label at $v$ has cost $\le c'$ and load $\le q'$ (2-cycle: dominance respects the predecessor), kill the labels at $v$ it dominates and push $(v, c', q')$
  \EndFor
\EndWhile
\State $f(v) \gets$ the least cost of a label at $v$
\end{algorithmic}
\end{algorithm}
```

- Walks may repeat nodes; `labeling_2cycle` forbids $u \to v \to u$ (not in the `vector` labeling).
- $b$ is the same from $t$.
- If row 1's run passes `labeling_max_queue_pops` (10⁶) or half the time limit, or
  finds a negative-cost cycle of zero demand, this labeling gives no bound. Then
  all-pairs bounds and reduced-cost fixing, which would run it again, are off,
  and so is everything else that needs a bound unless the
  [ng-paths](#ng-path-bounds-at-the-root) give one. A later row whose run fails
  is left out.
- `all_pairs_bounds` runs it from every node, giving $\ell(u, v)$; if any run fails, there is no $\ell$.

### Ng-path bounds at the root

`labeling_root ng`, the default, takes $f$, $b$ and $lb_e$ at the root from the
ng-path labeling of [bucket-graph-spprc](https://github.com/spoorendonk/bucket-graph-spprc)
(Baldacci et al. ng-paths, Sadykov et al. bucket graph) instead of the walk
labeling above, whose bounds stay where the ng-paths give none. An ng-path
returns to a node $v$ only after passing a node whose ng-set does not hold $v$.
In a timed run without edge rows (#251: 60 instances, one seed, one thread,
30 s), with the ng-path labeling run alone, `ng` solved 49 and `walk` 47, in
about half the mean time.

- **Graph**: two arcs per edge, $u \to v$ with cost $c_e - p_v$ and, on row 1, load $d_v$; the depot split into a source and a sink, so no path passes through a terminal. The source's profit and load are on the arcs out of it.
- **Rows**: the tightest edge resource row, or capacity row 1 when there is none, a valid relaxation, whatever `labeling_rows` says; `labeling_root_rows` [chooses others](#rows-the-ng-paths-carry).
- **Ng-sets**: the 8 nearest customers by edge cost.
- $lb_e$ is the least cost of an ng-path within the limits of the rows carried through $e$, over both its arcs, so an edge goes only when both do.
- **Strength**: on an edge row, either labeling's bounds can be the stronger. On row 1, never below the walk labeling's by default; `labeling_2cycle` can still be the stronger where $u \to v \to u$ is an ng-path, $u$ being no near neighbour of $v$.
- **Zero-demand customers with a negative cycle**, on which the walk labeling gives no bound: each customer's ng-set then also holds all those it reaches through zero-demand customers, so no walk repeats one without taking up load. With more than 32 such customers together there is no bound either.
- **Limits**: the time below, and `labeling_max_queue_pops` as that many labels' extensions per direction, counted at the graph's mean degree. Past either the ng-paths give no bound, nor do they when memory runs out or the row carried has no finite load window.
- **Time**: the labelings before the tree share half the time limit, one after the other: the walk labeling, the all-pairs bounds if on, then the ng-paths in what is left. So the walk labelings have the time they have under `walk`, and whenever they end in it their bounds are there, also when the ng-paths run out of time or work. Where they use up the half, the ng-paths do not start. The price is the walk labeling's time on top of the ng-paths'.
- **When only the ng-paths give bounds**, elimination and propagation use them, but all-pairs bounds and reduced-cost fixing stay off, as under `walk`: either would start the walk labeling that failed again, reduced-cost fixing with no limit but the solve's.
- All-pairs bounds keep the walk labeling; reduced-cost fixing has [its own option](#ng-path-bounds-in-the-tree).

### Rows the ng-paths carry

`labeling_root_rows` chooses the load $q$ of the root's ng-paths. The default
is `edge`, so an instance without edge rows gets row 1. In a timed run on 12
survey instances with 50 to 200 nodes (#253), `edge` solved the most and took
about half the time of `first` where all choices solved, while `both` ran into
half the time limit on 6.

| Value | Main resources |
|---|---|
| `first` | capacity row 1 |
| `capacity` | the tightest capacity row |
| `edge` | the tightest [edge resource row](#edge-resource-rows) |
| `both` | the tightest of each, two resources |
| `surrogate` | the sum of every capacity and edge row, each times 1 / limit |

- **Tightest**: the row under which the fewest customers fit, counted before the labeling. Each node has a weight, $d^k_i$ in a capacity row and the $w_i$ of the [node row](#edge-rows-as-capacity-rows) in an edge row; the terminals' weights are taken off the limit, and customers are counted in ascending weight until the rest is used up. Ties go to the smaller limit / total weight, then to the first row. The count does not see the profits: a row that they follow, as row 1 of the multi-capacity SPPRCLIB instances, can bound better than the tightest one.
- **Which rows count**, there and in the surrogate: those with a limit above 0 and below $10^{17}$. Under a limit of 0, all a route may use consumes nothing.
- **A missing row**: `capacity`, `edge` and `surrogate` fall back to capacity row 1 when no row of theirs counts, `both` to the one that does, or else to capacity row 1.
- **Arcs**: $u \to v$ consumes $l_{uv} + a_v$ of an edge row, the source's $a_s$ is on the arcs out of it, and the arc back to a tour's depot consumes $l_{u0}$ alone. A whole route consumes the same with node amounts split half and half onto the two arcs, so $lb_e$ is the same either way, while $f$ and $b$ would miss half an amount at their end.
- **Window**: an edge row's ends at $L + 10^{-6}$, the tolerance a solution is accepted with; the surrogate's at the sum of the rows' own window ends, each times 1 / limit.
- **Customers that consume nothing** on every row carried, nor on the edges between them, are treated as zero-demand customers are above.
- $f$, $b$ and $lb_e$ hold whatever the load, so every use of them stays valid.

## Elimination

$$ lb_e = \min\{ f(u) + c_e + b(v),\ f(v) + c_e + b(u) \} + p_0\,[\text{tour}] $$

$$ r_k(v) = \mathrm{dist}_k(s, v) + \mathrm{dist}_k(t, v) - d^k_v $$

```{pcode}
\begin{algorithm}
\caption{Elimination}
\begin{algorithmic}
\If{edge elimination is on and $UB$ is finite after the warm start (once)}
  \State fix $x_e = 0$ for every edge $e$ with $lb_e > UB$
  \State if node elimination is on, fix $y_i = 0$ at every customer whose edges are all fixed to 0
\EndIf
\State fix $y_v = 0$ at every customer $v$ with $r_k(v) > Q_k$ for some bounded row $k$
\end{algorithmic}
\end{algorithm}
```

Edge elimination: `edge_elimination` (true); node elimination: `edge_elimination_nodes` (true).

- With `labeling_join load`, $lb_e$ is raised to the join of the labels at $u$ and $v$ whose loads together fit $Q$ ($+\,d_0$ for a tour).
- With `labeling_root ng` (the default), $lb_e$ is the [ng-path bound](#ng-path-bounds-at-the-root) where there is one.
- $\mathrm{dist}_k(s, v)$ is the least row-$k$ demand of a path from $s$ to $v$, not counting $d^k_s$ (Dijkstra); $t = s$ on a tour; that reachability test is always on.
- The best seed's UB only prunes the warm start's own local-search graph.

## Sweep and chain fixing

For a fixed edge $e = \{a, i\}$ and an open edge $g$, a lower bound on every
route through both: with all-pairs bounds

$$ \ell_2(e, g) = \min \big[ \ell(s, u) + c_{uv} + \ell(v, u') + c_{u'v'} + \ell(v', t) \big] + p_0\,[\text{tour}] $$

over $uv$ and $u'v'$ the edges $e$ and $g$ in either order, each either way
round; without them, for $g = \{i, j\}$ (and alike at $a$)

$$ \mu(e, g) = \min\{f(a) + b(j),\ f(j) + b(a)\} + c_e - p_i + c_g + p_0\,[\text{tour}] $$

except $-\infty$ on a tour where $e$ and $g$ meet at the depot.

```{pcode}
\begin{algorithm}
\caption{Sweep and chain fixing}
\begin{algorithmic}
\For{each propagation call, with sweep and chain fixing on}
  \If{$UB$ improved} \Comment{sweep}
    \State fix $x_e = 0$ for every open $e$ with $lb_e > UB$; mark every edge unprocessed
    \State fix $y_i = 0$ at every node with no open edge
  \EndIf
  \For{each unprocessed edge $e$ with lower bound $\ge 1$} \Comment{chain}
    \State mark $e$ processed
    \If{all-pairs bounds}
      \State fix $x_g = 0$ for every open $g$ with $\ell_2(e, g) > UB$
    \Else
      \State fix $x_g = 0$ for every open $g$ that meets $e$ with $\mu(e, g) > UB$
    \EndIf
  \EndFor
  \State if the chain fixed an edge, fix $y_i = 0$ at every customer with no open edge
\EndFor
\end{algorithmic}
\end{algorithm}
```

Sweep and chain fixing: `bounds_propagation` (true). On a tour $s = t = 0$.

## Reduced-cost fixing

$$ \beta + \bar c^\top x > UB \;\Longrightarrow\; c^\top x > UB, \qquad \beta = z_{LP} - \bar c^\top x^* $$

for every route $x$ of the node's subtree, with $\bar c$ the node LP's reduced costs as HiGHS passes
them; each fixing applies a lower bound on $\bar c^\top x$ to this test.

```{pcode}
\begin{algorithm}
\caption{Reduced-cost fixing}
\begin{algorithmic}
\If{the strategy fires and the node LP is optimal}
  \State $\bar f, \bar b \gets$ labelings with edge costs $\bar c_e$ and profits $-\bar c_{y_i}$, without the 2-cycle rule
  \If{the labelings succeed}
    \State fix $x_e = 0$ for every open edge $e$ with $\beta + \bar{lb}_e > UB$
    \State fix $y_i = 0$ at every customer with no open edge left
    \If{fixing to 1 is on}
      \State fix $y_i = 1$ at every open customer $i$ with $L_i$ finite and $\beta + L_i > UB$
    \EndIf
  \EndIf
\EndIf
\end{algorithmic}
\end{algorithm}
```

Fixing to 1: `rc_fixing_to_one` (false).

- $\bar{lb}_e$: $lb_e$ from $\bar f, \bar b$, without the load join; $L_i$: the same labeling's bound on a whole route, rerun with $i$'s profit set to $-10^{30}$.
- `adaptive`: fires on each UB improvement; counting from its second run, stops for good after two runs in a row that fix under 5 edges to 0 and customers to 1 together.
- `root_only`: on the first UB; `on_ub_improvement`: on every one; `periodic`: every `rc_fixing_interval` (100) calls.
- A hyperplane column's reduced cost is folded into the $y_i$ it sums.

### Ng-path bounds in the tree

`rc_fixing_labeling ng` takes $\bar{lb}_e$ and $L_i$ from the
[ng-path labeling of the root](#ng-path-bounds-at-the-root) under the reduced
costs instead; $L_i$ is then the least $\bar{lb}_e$ with $i$'s profit at
$-10^{30}$. The default is `walk`: in a timed run without edge rows (#252: 60
instances, two seeds, 108 solves with each, one thread, 30 s), with ng-paths at
the root, both solved 86, but `ng` took about 5 % longer in the mean. Its rounds
took 60 s in all against 10 s and left the number of nodes the same on 82 of the
86, as ng-paths at the root leave little to fix.

- **Rows**: capacity row 1 only, whatever `labeling_rows` and `labeling_root_rows` say.
- **Rounds**: one graph serves every round, and only its arc costs change. Each round labels anew, over all loads and both directions; no label, bound, elimination or fixing of an earlier round's costs is used.
- **Ng-sets**: the 8 nearest customers by the problem's edge costs, not the round's, and every customer reached through zero-demand ones, whether or not the problem's costs give them a negative cycle, as later ones may. Where that is more than 32 customers together, a round whose reduced costs do give one fixes nothing.
- **Limits**: `labeling_max_queue_pops`, counted as at the root, and the solve's time limit. A round stopped by either fixes nothing, and one that starts past the time limit does no work.
- **Overrun**: the time limit also stops the setup of the graph's buckets, in a graph's first round, and the completion bounds before the labels, but only between their steps. So a round may overrun by the one of these it is in when the time is up (sizes on a complete graph of 1001 nodes):
  - making a new graph's arcs, loads and ng-sets, about 0.04 s;
  - one pass over the graph's buckets in one direction, about 0.34 s;
  - reading the bounds off the labels once all are found and joined; such a round still fixes.
- **Parallel tree search**: rounds that run at once have a graph each, kept for later rounds, so memory grows with the number that ever ran at once.
- Independent of `labeling_root`, but there is no reduced-cost fixing, with either labeling, when the root's walk labeling gave no bound.

## Warm-start heuristic

```{pcode}
\begin{algorithm}
\caption{Warm-start heuristic}
\begin{algorithmic}
\State seeds $\gets$ the $\max(k, \mathit{threads})$ best routes of 0, 1 or 2 customers that fit every row
\State $D \gets$ halfway from now to the time limit, so HiGHS keeps the other half
\For{$\max(k, 4 \cdot \mathit{threads})$ starts, taking the seeds in turn (in parallel), none after $D$}
  \State skip the seed if it uses an eliminated edge
  \State $P \gets$ \Call{LocalSearch}{seed} on the edges left after elimination
  \State 8 times, until $D$: $P' \gets$ \Call{LocalSearch}{Kick($P$)}, and $P \gets P'$ if better
\EndFor
\State $UB \gets \min(\text{the best objective of the seeds and every } P,\ \mathit{cutoff})$
\Function{LocalSearch}{$P$}
  \State up to $I$ times, make the first improving move of 2-opt, or-opt (chains of 1–3), swap (a visited for an unvisited customer), drop, add
\EndFunction
\Function{Kick}{$P$}
  \State a deterministic swap kick, or a relocate kick when no swap applies
\EndFunction
\end{algorithmic}
\end{algorithm}
```

$k$: `preproc_fast_restarts` (12); $I$: `heu_ws_ls_max_iter` (1000).

## LP-guided heuristic

```{pcode}
\begin{algorithm}
\caption{LP-guided heuristic}
\begin{algorithmic}
\If{HiGHS asks for a solution, $\ge N$ nodes after the last run}
  \State $(\bar x, \bar y) \gets$ the last separated LP; $\mathcal{G} \gets$ the reduced graphs (below) the strategy names
  \For{$r = 0, \ldots, R - 1$, on graph $r \bmod |\mathcal{G}|$, until $B$ ms have passed or the time limit}
    \State order $\gets$ customers by $\bar y$ descending (ties by profit/demand) on a graph's first restart, else shuffled
    \State $P \gets$ cheapest insertion in that order, then \Call{LocalSearch}{} (1000 iterations) and 8 kicks as above
  \EndFor
  \State offer the best $P$ to HiGHS if it beats the incumbent and is within the cutoff
\EndIf
\end{algorithmic}
\end{algorithm}
```

$N$: `heu_lpg_node_interval` (200); strategy: `heu_lpg_strategy` (0: all); $R$: `heu_lpg_deterministic_restarts` (32); $B$: `heu_lpg_budget_ms` (0: no limit). No restart or kick starts past $B$ or `time_limit`, since HiGHS checks its limit only between its own steps; with neither the result is deterministic.

- *LP threshold*: in edge order, edges with $\bar x_e > \theta_e$ or both ends active ($s$, $t$, $\bar y > \theta_n$, or an end of an edge taken before).
- *RINS*: the incumbent's edges and edges with $\bar x_e > \theta_{lp}$; before an incumbent, LP threshold with $\theta_e = 0.1$, $\theta_n = 0.5$.
- *Neighbourhood*: edges with $\bar x_e > \theta_s$ and all edges among their ends, $s$ and $t$.

$\theta_e$: `heu_lpg_edge_threshold` (0.1); $\theta_n$: `heu_lpg_node_threshold` (0.5); $\theta_{lp}$: `heu_lpg_lp_threshold` (0.1); $\theta_s$: `heu_lpg_seed_threshold` (0.3).

## Hyperplane branching

$$ z_h = a_h^\top y, \qquad z_h \in \mathbb{Z} $$

```{pcode}
\begin{algorithm}
\caption{Hyperplane branching}
\begin{algorithmic}
\For{each hyperplane $a_h$ of the chosen families}
  \State add an integer column $z_h$ and the row $z_h - a_h^\top y = 0$
\EndFor
\State HiGHS branches on $z_h$ as on any column: $z_h \le \lfloor \bar z_h \rfloor$ or $z_h \ge \lceil \bar z_h \rceil$
\end{algorithmic}
\end{algorithm}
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
| Formulation, reachability test | every bounded row |
| Rounded capacity, multistar, rounded GLM | every bounded row with $Q_k > 0$; `most_violated`: per set the most violated row's cut; `first`: row 1. `capacity_cut_surrogate` adds the surrogate row $\sum_k d^k / Q_k$ over those rows, when two or more, to RCI and RGLM; `capacity_cut_edge_rows` adds each [edge row's node row](#edge-rows-as-capacity-rows) to all three |
| Labeling: elimination, propagation, RC fixing, SPI | row 1; `all`: the maximum over row 1 and each bounded row; `surrogate`: row 1 and the surrogate row; `vector`: the maximum of row 1 and one labeling with a load per bounded row. With `labeling_root ng` (the default), the root's bounds are on the rows of [`labeling_root_rows`](#rows-the-ng-paths-carry) instead, where the ng-paths give any |
| Join of labeling halves, LP-guided tie-break, cluster seeds | row 1 |
| Demand and cluster hyperplanes | row 1 and each bounded row with $Q_k > 0$, each only when its demands off $s$ are integer |
| Subtour elimination, comb, cycle cover, path inequalities | none |

## Edge resource rows

$$ \sum_{e \in E} l^r_e x_e + \sum_{i \in V} a^r_i y_i \le L_r, \qquad r = 1, \dots, R $$

- **Formulation:** one row each with $L_r < 10^{17}$ and an amount above 0. A tour's depot edge, $x_e = 2$, counts twice; $y_0 = 1$, so $a^r_0$ always counts.
- **The cuts and bounds ignore them:** the cuts, labeling bounds, elimination, propagation and fixing work on the relaxation without them, which stays valid. The exceptions are the optional [cycle cover](#cycle-cover) and [path inequalities](#path-inequalities), which cut on each row with $L_r < 10^{17}$, the capacity cuts on each row's node row, below, and the root's ng-path bounds, which [carry an edge row](#rows-the-ng-paths-carry) by default.
- **Heuristics:** every move of the warm-start and LP-guided heuristics keeps every row. A move that leaves the objective as it is, as every reordering at zero travel cost, is taken when it frees room under the rows (the tightest row's slack relative to its limit, then their sum); insertion breaks cost ties by the smaller share of the remaining limits, and the local search adds the customer with the largest gain per share.
- **R = 0** (the default) gives the model without them.

### Edge rows as capacity rows

Each visited node has two edges (one at an s–t path's $s$ and $t$), and each
edge's amount is shared by its two ends, so every row with $0 < L < 10^{17}$
implies the node row

$$ \sum_{i \in V} w_i y_i \le L, \qquad w_i = a_i + \tfrac12 \min(m_{1i} + m_{2i},\; 2\, l_{0i}) $$

with $m_{1i} \le m_{2i}$ the two least amounts on the edges at $i$, and $w_i =
a_i + m_{1i}/2$ at $s$ and $t$ of a path. The term $2\,l_{0i}$ (at the depot:
$2\,m_{10}$) is a tour's only, and absent without an edge $0 - i$: it is for
the 2-node tour $0 - i - 0$, which uses the depot edge twice; without it the
row cuts that tour off. A path's nodes between $s$ and $t$ have
$a_i + (m_{1i} + m_{2i})/2$. With `capacity_cut_edge_rows`,
rounded capacity, multistar and rounded GLM cut on it as on a capacity row,
under `capacity_cut_rows`. The row itself is not added to the LP.

- The node weight is Sokkappa's (1990); the 2-node tour term is cptp's.
- A node no route can visit has $w_i = a_i$, and $L$ carries a relative slack of $10^{-9}$ against rounding.
- **Measured (#250, #261)**, off against on. At the root node (#250), for the defaults and for RCI, multistar and RGLM each alone:
  - Survey, 72 instances: no gain. The mean gap closed is between −1% and +0.6% per family, with roots both better and worse in every family.
  - Drone, 36 instances: a small gain, mostly from multistar, and no root worse in any family. With the defaults, 5 roots at E2.5 and E5 with $n \le 100$ gain one profit unit. E10 and $n = 200$ gain nothing, except one E2.5 root at $n = 200$ that gains with multistar alone.
  - Cost: the separation time of RCI and RGLM rises up to about 5.5 times on survey and 2 times on drone. On survey that is still small next to the root's time.
  - Full solves (#261), the 24 drone instances at E2.5, E5 and E10 with $n \in \{50, 100\}$, one thread, 30 s: the same instances solved, and no solve time gain beyond the run's noise, also at E2.5 and E5, where the roots gained. At E10, where it gains nothing, its solve time cost is not measurable.
  - So the option stays off. It may still pay where an edge row binds more tightly than in these sets.
