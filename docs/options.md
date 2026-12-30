# Solver options

- Options are `--key value` pairs on `cptp-solve` and `python -m cptp` (`--help`, `--version`, `--highs_help` and `--verbose` stand alone), and `("key", "value")` tuples in Python's `Model.solve` (which takes the source and target from the problem).
- The defaults below hold on every interface.
- Only `cptp-solve` has `--highs_help`; only `python -m cptp` has `--verbose`, a flag without a value.
- Which capacity rows the row-aware options use: [Method](method.md#several-capacity-rows).

The block is `cptp-solve --help`, word for word.

<!-- cptp-solve --help: begin -->
```text
cptp-solve — Capacitated Profitable Tour Problem solver

Usage: cptp-solve <instance> [--source <node>] [--target <node>] [--<option> <value> ...]

An instance has m >= 1 capacity rows (row 0 is the first), and a solution
satisfies every row; the options below say which rows each component uses.

Boolean options (shown as true/false) also take 1/0 or on/off, in any case;
any other value is an error.

General:
  --source <node>                          Source node (overrides file value)
  --target <node>                          Target node (overrides file value)
                                           If source != target, solves s-t path
  --cutoff <value>                         Accept only tours at or below value (default none)
                                           (Infeasible if no tour is); a known optimum proves it
  --time_limit <sec>                       Wall-clock limit, preprocessing included, but HiGHS
                                           gets at least 0.1 s; 0 or none: no limit (default none)
                                           (the labelings before HiGHS stop at half of it,
                                           the local search at half of what is left).
                                           HiGHS checks it only between its own steps, so a
                                           large instance can end late: by up to about 10 s at
                                           1000 nodes and 500000 edges, in its root rounding
  --threads N                              Threads for HiGHS and cptp's own parallel work
                                           (default: half the hardware threads, rounded up)
  --random_seed N                          Random seed for HiGHS and heuristics (default 0)
  --output_flag true/false                 HiGHS console output (default true)

Bounds & Preprocessing:
  --labeling_elim_bounds true/false        Capacity-aware labeling bounds (default true)
                                           When false, disables edge elim & propagation
  --labeling_max_queue_pops N              Max queue pops per labeling run
                                           (default 1000000, 0=unlimited)
  --labeling_rows first|all|surrogate|vector
                                           Capacity rows the labeling bounds use (default first:
                                           row 0; all: row 0 and every bounded row, combined;
                                           surrogate: row 0 and sum_k d_k/Q_k; vector: loads on every row)
  --labeling_join min|load                 Edge elimination joins the labeling halves at
                                           their cheapest labels (min) or by row-0 load (default load)
  --labeling_2cycle true/false             2-cycle elimination in the preprocessing single-row
                                           labelings (default false; not the vector or in-tree RC ones)
  --labeling_root walk|ng                  Labeling behind the root's bounds (default ng: ng-paths,
                                           after the walk labeling, whose bounds stay where
                                           ng-paths give none; walk: that labeling alone, the
                                           one rows, join and 2cycle above are for)
  --labeling_root_rows first|capacity|edge|both|surrogate
                                           Rows those ng-paths carry (default edge: the
                                           tightest edge row; first: capacity row 0; capacity:
                                           the tightest capacity row; both: the tightest of each;
                                           surrogate: all rows, each times 1/limit; capacity
                                           row 0 where there is no such row)
  --all_pairs_bounds true/false            All-pairs bounds for propagation + SPI
                                           (default false)
  --edge_elimination true/false            Edge elimination (default true, needs bounds)
  --edge_elimination_nodes true/false      Node fixing from eliminated edges
                                           (default true, needs bounds)

Propagation:
  --bounds_propagation true/false          Bounds-based domain propagation
                                           (default true, needs bounds)
  --rc_fixing <strategy>                   Reduced-cost fixing strategy (default adaptive)
                                           off|root_only|on_ub_improvement|periodic|adaptive
  --rc_fixing_interval N                   Interval for periodic strategy (default 100)
  --rc_fixing_to_one true/false            Fix-to-1 for node variables
                                           (default false, expensive)
  --rc_fixing_labeling walk|ng             Labeling behind reduced-cost fixing (default walk:
                                           on the rows of --labeling_rows; ng: ng-paths under row 0)

Heuristics:
  Warm-start (construction + local search):
  --heu_ws true/false                      Enable warm-start heuristic (default true)
  --heu_ws_ls_max_iter N                   Local search iteration limit (default 1000)
  --preproc_fast_restarts N                Warm-start construction pool size
                                           (default 12, raised to the thread count)

  LP-guided (B&C callback):
  --heu_lpg true/false                     Enable LP-guided heuristic (default true)
  --heu_lpg_strategy N                     0=all (default), 1=LP-threshold, 2=RINS, 3=neighborhood
  --heu_lpg_budget_ms N                    Time budget per callback in ms (default 0 = no limit)
  --heu_lpg_node_interval N                Callback cadence in B&B nodes (default 200)
  --heu_lpg_deterministic_restarts N       Fixed restarts per callback (default 32)
  --heu_lpg_edge_threshold X               LP-threshold edge cutoff (default 0.1)
  --heu_lpg_node_threshold X               LP-threshold node cutoff (default 0.5)
  --heu_lpg_lp_threshold X                 RINS LP edge cutoff (default 0.1)
  --heu_lpg_seed_threshold X               Neighborhood seed edge cutoff (default 0.3)

  HiGHS sub-MIP:
  --heu_highs_submip_sec true/false        SEC in HiGHS sub-MIPs (default true)

Separation (global):
  --separation_interval N                  Separate every N-th callback (default 1)
  --separation_tol X                       Fractional separation tolerance (default 0.1)
  --max_cuts_per_round N                   Global cut cap: pool all cuts, sort by
                                           violation, add top N (default 10, 0=unlimited)
  --max_cuts_<family> N                    One family's cuts per round, most violated first,
                                           before max_cuts_per_round (default unlimited, as is 0);
                                           <family>: sec|rci|multistar|comb|rglm|spi. max_cuts_sec
                                           also caps SEC in HiGHS sub-MIPs, where the default
                                           is 3 and 0 adds none
  --root_sepa_rounds highs|unlimited|N     Round cap of HiGHS's root cut loop
                                           (default highs: 2*sqrt(log2 tree size); first root pass only)
                                           The loop also ends on a round without cuts, which
                                           separation_interval > 1 can cause
  --root_sepa_stall highs|unlimited|N      Stalled rounds before the root cut loop
                                           stops (default highs: 3)

Separation (per cut family):
  --enable_<family> true/false             Enable/disable a cut family

  --enable_sec true/false                  SEC (default true)
  --enable_rci true/false                  RCI (default true)
  --enable_multistar true/false            Multistar (default true)
  --enable_comb true/false                 Comb (default false)
  --enable_rglm true/false                 RGLM (default false)
  --enable_cycle_cover true/false          Cycle cover cuts of the edge resource rows
                                           (default false)
  --enable_path_ineq true/false            Path inequalities of the edge resource rows
                                           (default false)
  --capacity_cut_rows all|most_violated|first
                                           Capacity rows RCI, multistar and RGLM cuts come from (default all:
                                           every row with 0 < Q < 1e17; most_violated: per set, the
                                           row with the most violated cut; first: row 0)
  --capacity_cut_surrogate true/false      RCI and RGLM also cut on the surrogate row
                                           sum_k d^k/Q_k of the bounded rows (default false)
  --capacity_cut_edge_rows true/false      RCI, multistar and RGLM also cut on a node row
                                           derived from each edge resource row (default false)
                                           May pay where an edge row binds more tightly
                                           than in the drone benchmarks (docs/method.md)
  --multistar_largest_side true/false      Multistar also cuts on each target's largest
                                           depot-target min-cut side (default true)
  --multistar_side_components true/false   That largest side also keeps the support's
                                           components cut off from depot and target
                                           (default false)

  SPI (requires --all_pairs_bounds true):
  --enable_spi true/false                  SPI (default false)
  --spi_max_dp_size N                      Largest node set for exact Held-Karp
                                           lower bound; O(2^N·N²) (default 15)
  --spi_max_seeds N                        Infeasible pairs to grow into larger
                                           cuts, most-violated first (default 50)
  --spi_max_grow_candidates N              High-y nodes tried when extending a
                                           seed pair (default 40)

Branching:
  --branch_hyper <mode>                    Hyperplane branching mode (default off)
                                           off|pairs|clusters|demand|cardinality|all
                                           One integer column z = a.y per
                                           hyperplane, branched on by HiGHS

HiGHS:
  Presolve is always disabled (cptp requires stable column mapping).
  --parallel off                           One HiGHS search tree: the same run every time
                                           (HiGHS's default: parallel when threads > 1)
  --highs_help                             Print all HiGHS options and exit
  --version                                Print cptp-solve and HiGHS versions, then exit

Output (stdout; the solver's log comes after the first line, and with
--output_flag false only HiGHS's option errors do):
  Instance: <name> (<n> nodes, <e> edges, tour from depot <d>)
                                           or `path <s> -> <t>`, and `, <m> capacity rows` when m > 1
  Tour: <node> -> <node> -> ... -> <node>  `Path:` for an s-t path; no nodes without a solution
  Objective: <obj>  Bound: <bound>  Gap: <percent>%  Time: <sec>s  Nodes: <count>
  then the cut, phase and fixing statistics. The objective is travel cost minus
  collected profit. Gap is HiGHS's relative gap; at most 0.01% means optimal
  within HiGHS's default tolerance (mip_rel_gap).

Exit status:
  0 when the solve ended with a solution: optimal, feasible or at a limit.
  1 when it ended without one: the instance is infeasible (or no tour is at or
  below the cutoff), the solve failed,
  or a limit or an interrupt came before any solution (the Tour line lists
  no nodes, Gap inf); and on bad arguments or a bad instance file, whose
  message goes to stderr.

Any other --key value pair is passed to HiGHS as a HiGHS option (--highs_help lists
them); one HiGHS rejects is ignored, with a warning in the log.
```
<!-- cptp-solve --help: end -->
