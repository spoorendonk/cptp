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

```{pcode}
\begin{algorithm}
\caption{Separation round}
\begin{algorithmic}
\For{each of the 1st, $(1+k)$th, $(1+2k)$th, $\ldots$ main-MIP separation callbacks, $k$ = \texttt{separation\_interval} (1)}
  \State $T \gets$ Gomory–Hu tree (Gusfield) of the support graph $\{e : x_e > 10^{-6}\}$, rooted at the depot
  \State run the enabled separators on $(x, y, T)$ in parallel
  \State keep each family's \texttt{max\_cuts\_<family>} (all) most violated cuts
  \State add the \texttt{max\_cuts\_per\_round} (10; 0: all) most violated of those kept
\EndFor
\end{algorithmic}
\end{algorithm}
```

## Subtour elimination

$$ x(\delta(S)) \ge \rho\, y_i, \quad i \in S \subseteq V \setminus \{0\}, \quad \rho = 1 \text{ if } t \in S \text{ (s–t path)}, \text{ else } 2 $$

```{pcode}
\begin{algorithm}
\caption{Subtour elimination}
\begin{algorithmic}
\For{each $i \ne 0$ with $y_i > \varepsilon$}
  \State $(S, f) \gets$ the depot–$i$ minimum cut in $T$, $i \in S$
  \If{$\rho\, y_i - f > \varepsilon$}
    \State add $x(\delta(S)) \ge \rho\, y_i$
  \EndIf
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
\For{each $S \in C$ and each capacity row}
  \If{the cut on $S$ is violated by $> \varepsilon$}
    \Repeat
      \While{dropping some node of $S$ raises the violation by $> \varepsilon$}
        \State drop one such node
      \EndWhile
      \While{adding some node $\notin \{0, t\}$ adjacent to $S$ ($x_e > \varepsilon$) raises it by $> \varepsilon$}
        \State add one
      \EndWhile
    \Until{$S$ is unchanged}
    \State keep the cut on $S$
  \EndIf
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
\For{each $i \notin \{0, t\}$ with $y_i > \varepsilon$}
  \For{$S$ in \{the $i$-side of the depot–$i$ minimum cut in $T$\} ($\cup$ \{$i$'s largest side\}) without $t$}
    \For{each capacity row with $Q' > 0$}
      \State add the GLM on $S$ if violated by $> \varepsilon$
    \EndFor
  \EndFor
\EndFor
\end{algorithmic}
\end{algorithm}
```

`multistar_largest_side` (off) adds the largest $i$-side, connected to $i$, of
any depot–$i$ minimum cut.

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
  \For{each capacity row with $Q' > 0$}
    \If{$k \ge 2$ and $r > \varepsilon$}
      \State add the RGLM on $S$ if violated by $> \varepsilon$
    \EndIf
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
\State $G \gets$ the support graph: the edges with $x_e > \max(\varepsilon, 10^{-7})$
\For{each level: the nodes on an edge of $G$ with $y_v > \varepsilon$, by $y$ descending, a new level where $y$ drops by $> 10^{-7}$}
  \For{each node $v$ of the level not in a component $H$ (before cleanup) found at this level}
    \State $\lambda \gets (1 - 10^{-7})\, y_v$; $H \gets$ the component of $v$ over the edges of $G$ with $x_e < \lambda$, its nodes of any $y$
    \State $D \gets$ the edges of $G$ in $\delta(H)$ with $x_e \ge \lambda$
    \If{$|D| \ge 3$}
      \Repeat
        \State drop from $H$ each node inside $H$ that two teeth of $D$ hit
        \State add to $H$ each node outside $H$ that two teeth of $D$ with a kept inside end hit
        \State $D \gets$ the edges of $G$ in $\delta(H)$ with $x_e \ge \lambda$
      \Until{$H$ is unchanged, or after 10 rounds}
      \If{$H$ is unchanged, $|H| \ge 3$ and $|D| \ge 3$ is odd}
        \State add the comb $(H, D)$ if violated by $> \varepsilon$
      \EndIf
    \EndIf
  \EndFor
\EndFor
\end{algorithmic}
\end{algorithm}
```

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
  \State $C \gets \{i, j\}$
  \For{$v \in K$}
    \If{$\mathrm{LB}(\{u, v\}) > UB$ for every $u \in C$}
      \State $C \gets C \cup \{v\}$
    \EndIf
  \EndFor
  \State add $\sum_{v \in C} y_v \le 1$ if violated by $> \varepsilon$ and new; keep $\{i, j\}$ as a seed
\EndFor
\For{the \texttt{spi\_max\_seeds} (50) most violated seeds $\{i, j\}$}
  \State $S \gets \{i, j\}$
  \For{$v$ among the first \texttt{spi\_max\_grow\_candidates} (40) of $K$, while $|S| <$ \texttt{spi\_max\_dp\_size} (15)}
    \If{$\mathrm{LB}(S \cup \{v\}) > UB$}
      \State $S \gets S \cup \{v\}$
    \EndIf
  \EndFor
  \If{$|S| \ge 3$}
    \While{$|S| > 3$ and $\mathrm{LB}(S \setminus \{v\}) > UB$ for some $v$}
      \State drop the $v$ with the highest LB (lowest $y_v$ on ties)
    \EndWhile
    \State add $\sum_{v \in S} y_v \le |S| - 1$ if violated by $> \varepsilon$ and not implied by a cut above
  \EndIf
\EndFor
\end{algorithmic}
\end{algorithm}
```

- LB is exact Held–Karp dynamic programming, $O(2^{|S|} |S|^2)$.
- SPI need `all_pairs_bounds true`.
- A variant of García's (2009) node-incompatibility inequalities, rooted in the shortest-path bounds of Aneja et al. (1983); the Held–Karp bound is cptp's own.

## Cross-row lifted cover

$$ x(\delta(S)) \ge 2 \sum_{i \in S} w_i y_i + 2 \sum_{e \in \delta(S)} w_{o(e)}\, x_e, \qquad w = \alpha / (|C| - 1),\ w_0 = 0 $$

for a lifted cover inequality $\alpha^\top z \le |C| - 1$ valid for all
bounded rows together (not for each alone), with $z_i = y_i$ in $S$ and
$z_j = x(\delta(S) \cap \delta(j))$ outside.

```{pcode}
\begin{algorithm}
\caption{Cross-row lifted cover}
\begin{algorithmic}
\For{$S$ in \{minimum-cut and largest sides of each $i \notin \{0, t\}$ with $y_i > \varepsilon$\} $\cup$ \{$V'$\}, each without 0 and $t$}
  \State $K \gets$ nodes $j \ne 0$ with $z_j > 10^{-9}$
  \For{each bounded row $k$ with $Q_k > 0$}
    \State $C \gets$ nodes of $K$ with $d^k_i > 0$ by $(1 - z_i)/d^k_i$ until $d^k(C) > Q_k$, made minimal dropping the lowest $z$ first
    \State $\alpha \gets$ sequential lifting of $K \setminus C$ by $z$ descending (exact DP), each $\alpha_j = |C| - 1$ minus the least knapsack value over the bounded rows, i.e. the largest single-row coefficient
    \State add the cut if violated by $> \varepsilon$
  \EndFor
\EndFor
\end{algorithmic}
\end{algorithm}
```

The cover heuristic is Crowder, Johnson and Padberg's.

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
    \If{no label at $v$ has cost $\le c'$ and load $\le q'$ (2-cycle: dominance respects the predecessor)}
      \State kill the labels at $v$ it dominates; push $(v, c', q')$
    \EndIf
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

```{pcode}
\begin{algorithm}
\caption{Elimination}
\begin{algorithmic}
\If{$UB$ is finite after the warm start (once)}
  \For{each edge $e$}
    \If{$lb_e > UB$}
      \State $x_e \gets 0$
    \EndIf
  \EndFor
  \If{\texttt{edge\_elimination\_nodes}}
    \For{each customer $i$}
      \If{every edge at $i$ is fixed to 0}
        \State $y_i \gets 0$
      \EndIf
    \EndFor
  \EndIf
\EndIf
\For{each bounded row $k$ and customer $v$}
  \If{$2\,\mathrm{dist}_k(s, v) - d^k_v > Q_k$ (tour), or $\mathrm{dist}_k(s, v) + \mathrm{dist}_k(t, v) - d^k_v > Q_k$ (path)}
    \State $y_v \gets 0$
  \EndIf
\EndFor
\end{algorithmic}
\end{algorithm}
```

- With `labeling_join load`, $lb_e$ is raised to the join of the labels at $u$ and $v$ whose loads together fit $Q$ ($+\,d_0$ for a tour).
- $\mathrm{dist}_k$ is a least-demand path (Dijkstra); that reachability test is always on.
- The best seed's UB only prunes the warm start's own local-search graph.

## Sweep and chain fixing

```{pcode}
\begin{algorithm}
\caption{Sweep and chain fixing}
\begin{algorithmic}
\For{each propagation call}
  \If{$UB$ improved} \Comment{sweep}
    \For{each open edge $e$}
      \If{$lb_e > UB$}
        \State fix $x_e = 0$
      \EndIf
    \EndFor
    \State fix $y_i = 0$ at every node with no open edge
    \State mark every edge unprocessed
  \EndIf
  \For{each unprocessed edge $\{a, i\}$ with lower bound $\ge 1$} \Comment{chain}
    \State mark it processed
    \If{all-pairs bounds}
      \For{each open edge $\{u, v\}$}
        \If{over both orientations of each edge and both orders, $\min \ell(s, \cdot) + c_{ai} + \ell(\cdot, \cdot) + c_{uv} + \ell(\cdot, t) + p_0\,[\text{tour}] > UB$}
          \State fix $x_{uv} = 0$
        \EndIf
      \EndFor
    \Else
      \For{each open edge $\{i, j\}$ (and alike $\{k, a\}$), skipping on a tour an edge that meets $\{a, i\}$ at the depot (no bound)}
        \If{$\min\{f(a) + b(j),\ f(j) + b(a)\} + c_{ai} - p_i + c_{ij} + p_0\,[\text{tour}] > UB$}
          \State fix $x_{ij} = 0$
        \EndIf
      \EndFor
    \EndIf
  \EndFor
  \If{the chain fixed an edge}
    \State fix $y_i = 0$ at every customer with no open edge
  \EndIf
\EndFor
\end{algorithmic}
\end{algorithm}
```

On a tour $s = t = 0$.

## Reduced-cost fixing

$$ c^\top x \ge z_{LP} - \bar c^\top x^* + \bar c^\top x \quad \text{for every } x \text{ satisfying the LP rows} $$

```{pcode}
\begin{algorithm}
\caption{Reduced-cost fixing}
\begin{algorithmic}
\If{the strategy fires and the node LP is optimal}
  \State $\bar f, \bar b \gets$ labelings with edge costs $\bar c_e$ and profits $-\bar c_{y_i}$, without the 2-cycle rule
  \For{each open edge $e$}
    \If{$z_{LP} - \bar c^\top x^* + \bar{lb}_e > UB$} \Comment{$\bar{lb}_e$ from $\bar f, \bar b$ without the load join}
      \State fix $x_e = 0$
    \EndIf
  \EndFor
  \If{\texttt{rc\_fixing\_to\_one}}
    \For{each open customer $i$}
      \State $L \gets$ the same labeling bound with $i$'s profit set to $-10^{30}$
      \If{$L$ is finite and $z_{LP} - \bar c^\top x^* + L > UB$}
        \State fix $y_i = 1$
      \EndIf
    \EndFor
  \EndIf
\EndIf
\end{algorithmic}
\end{algorithm}
```

- `adaptive`: fires on each UB improvement; counting from its second run, stops for good after two runs in a row with under 5 fixings.
- `root_only`: on the first UB; `on_ub_improvement`: on every one; `periodic`: every `rc_fixing_interval` (100) calls.
- A hyperplane column's reduced cost is folded into the $y_i$ it sums.

## Warm-start heuristic

```{pcode}
\begin{algorithm}
\caption{Warm-start heuristic}
\begin{algorithmic}
\State $k \gets$ \texttt{preproc\_fast\_restarts} (12)
\State seeds $\gets$ the $\max(k, \mathit{threads})$ best routes of 0, 1 or 2 customers that fit every row
\For{$\max(k, 4 \cdot \mathit{threads})$ starts, taking the seeds in turn (in parallel), none after the time limit}
  \State skip the seed if it uses an eliminated edge
  \State $R \gets$ \Call{LocalSearch}{seed} on the edges left after elimination
  \For{8 times, until the time limit}
    \State $R' \gets$ \Call{LocalSearch}{Kick($R$)}
    \If{$R'$ is better}
      \State $R \gets R'$
    \EndIf
  \EndFor
\EndFor
\State $UB \gets$ the best of the seeds and every $R$
\Function{LocalSearch}{$R$}
  \State up to \texttt{heu\_ws\_ls\_max\_iter} (1000) times, make the first improving move of 2-opt, or-opt (chains of 1–3), swap (a visited for an unvisited customer), drop, add
\EndFunction
\Function{Kick}{$R$}
  \State a deterministic swap kick, or a relocate kick when no swap applies
\EndFunction
\end{algorithmic}
\end{algorithm}
```

## LP-guided heuristic

```{pcode}
\begin{algorithm}
\caption{LP-guided heuristic}
\begin{algorithmic}
\If{HiGHS asks for a solution, $\ge$ \texttt{heu\_lpg\_node\_interval} (200) nodes after the last run}
  \State $(\bar x, \bar y) \gets$ the last separated LP
  \State graphs $\gets$ the reduced graphs \texttt{heu\_lpg\_strategy} (0: all) names:
  \State $\quad$ \textit{LP threshold}: in edge order, edges with $\bar x_e > 0.1$ or both ends active ($s$, $t$, $\bar y > 0.5$, or an end of an edge taken before)
  \State $\quad$ \textit{RINS}: the incumbent's edges and edges with $\bar x_e > 0.1$; LP threshold before an incumbent
  \State $\quad$ \textit{neighbourhood}: edges with $\bar x_e > 0.3$ and all edges among their ends, $s$ and $t$
  \For{$r = 0, \ldots,$ \texttt{heu\_lpg\_deterministic\_restarts} (32) $- 1$, on graph $r \bmod |\mathit{graphs}|$ (graph 0 first), until \texttt{heu\_lpg\_budget\_ms} have passed (0, the default: no limit, deterministic)}
    \State order $\gets$ customers by $\bar y$ descending (ties by profit/demand) on a graph's first restart, else shuffled
    \State $R \gets$ cheapest insertion in that order, then \Call{LocalSearch}{} (1000 iterations) and 8 kicks as above
  \EndFor
  \State offer the best $R$ to HiGHS if it beats the incumbent and is within the cutoff
\EndIf
\end{algorithmic}
\end{algorithm}
```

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
