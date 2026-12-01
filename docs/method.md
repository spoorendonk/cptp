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
- With `multistar_largest_side` (off), also the largest $i$-side, connected to $i$, of any depot–$i$ minimum cut.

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

## Cross-row lifted cover

$$ x(\delta(S)) \ge 2 \sum_{i \in S} w_i y_i + 2 \sum_{e \in \delta(S)} w_{o(e)}\, x_e, \qquad w = \alpha / (|C| - 1),\ w_0 = 0 $$

for a lifted cover inequality $\alpha^\top u \le |C| - 1$ over binary node
indicators $u$: it holds for every set of nodes other than 0 that fits all
bounded rows together (not for each row alone). The LP point picks the cover and the lifting order
through $z_i = y_i$ in $S$ and $z_j = x(\delta(S) \cap \delta(j))$ outside.

```{pcode}
\begin{algorithm}
\caption{Cross-row lifted cover}
\begin{algorithmic}
\For{each candidate set $S$}
  \State $K \gets$ nodes $j \ne 0$ with $z_j > 10^{-9}$
  \For{each bounded row $k$ with $Q_k > 0$}
    \State $C \gets$ a minimal cover of row $k$ in $K$, skipped unless $|C| \ge 2$; $\alpha_i \gets 1$ on $C$
    \For{$j \in K \setminus C$, by $z_j$ descending}
      \State $\alpha_j \gets$ the largest of its exact single-row lifting coefficients
    \EndFor
    \State add the cut if violated by $> \varepsilon$
  \EndFor
\EndFor
\end{algorithmic}
\end{algorithm}
```

- Candidate sets, each without 0 and $t$: the minimum-cut and largest sides of each $i \notin \{0, t\}$ with $y_i > \varepsilon$, and $V'$.
- Cover: the nodes of $K$ with $d^k_i > 0$ by $(1 - z_i)/d^k_i$ ascending until $d^k(C) > Q_k$, made minimal dropping the lowest $z$ first (Crowder, Johnson and Padberg).
- Row $k'$'s coefficient for $j$: $|C| - 1$ minus the largest $\alpha$-value of a subset of $C$ and the nodes lifted before $j$ that fits in $Q_{k'} - d^{k'}_j$, an exact knapsack DP.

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
- If row 1's run passes `labeling_max_queue_pops` (10⁶) or the time limit, or
  finds a negative-cost cycle of zero demand, there is no bound and everything
  that needs one is off; a later row whose run fails is left out.
- `all_pairs_bounds` runs it from every node, giving $\ell(u, v)$; if any run fails, there is no $\ell$.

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

## Warm-start heuristic

```{pcode}
\begin{algorithm}
\caption{Warm-start heuristic}
\begin{algorithmic}
\State seeds $\gets$ the $\max(k, \mathit{threads})$ best routes of 0, 1 or 2 customers that fit every row
\For{$\max(k, 4 \cdot \mathit{threads})$ starts, taking the seeds in turn (in parallel), none after the time limit}
  \State skip the seed if it uses an eliminated edge
  \State $P \gets$ \Call{LocalSearch}{seed} on the edges left after elimination
  \State 8 times, until the time limit: $P' \gets$ \Call{LocalSearch}{Kick($P$)}, and $P \gets P'$ if better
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
  \For{$r = 0, \ldots, R - 1$, on graph $r \bmod |\mathcal{G}|$, until $B$ ms have passed}
    \State order $\gets$ customers by $\bar y$ descending (ties by profit/demand) on a graph's first restart, else shuffled
    \State $P \gets$ cheapest insertion in that order, then \Call{LocalSearch}{} (1000 iterations) and 8 kicks as above
  \EndFor
  \State offer the best $P$ to HiGHS if it beats the incumbent and is within the cutoff
\EndIf
\end{algorithmic}
\end{algorithm}
```

$N$: `heu_lpg_node_interval` (200); strategy: `heu_lpg_strategy` (0: all); $R$: `heu_lpg_deterministic_restarts` (32); $B$: `heu_lpg_budget_ms` (0: no limit, deterministic).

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
| Formulation, reachability test, cross-row lifted cover | every bounded row |
| Rounded capacity, multistar, rounded GLM | every bounded row with $Q_k > 0$; `most_violated`: per set the most violated row's cut; `first`: row 1. `capacity_cut_surrogate` adds the surrogate row $\sum_k d^k / Q_k$ over those rows, when two or more, to RCI and RGLM |
| Labeling: elimination, propagation, RC fixing, SPI | row 1; `all`: the maximum over row 1 and each bounded row; `surrogate`: row 1 and the surrogate row; `vector`: the maximum of row 1 and one labeling with a load per bounded row |
| Join of labeling halves, LP-guided tie-break, cluster seeds | row 1 |
| Demand and cluster hyperplanes | row 1 and each bounded row with $Q_k > 0$, each only when its demands off $s$ are integer |
| Subtour elimination, comb | none |
