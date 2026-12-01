# Results

What the solver's speed was measured to be, and which earlier results not to
trust: see [Known issues in earlier results](#known-issues-in-earlier-results).

## Multi-capacity results

The branch-and-cut (`capacity_cut_rows=all`) on one thread (`parallel off`,
`threads 1`) and on eight (`parallel on`, `threads 8`), against two of PathWyse
1.1.0's algorithms: `PWDefault` with its shipped settings, and `PWBucket`
with the release's suggested settings for cyclic networks. PathWyse has no
thread count: it can use at most two threads per algorithm, by running its
forward and backward labeling in parallel, and both algorithms ran that way.
Each cell gives the instances solved within 600 s, out of 10 (the
branch-and-cut stops at HiGHS's default relative gap of 0.01%), and the
shifted geometric mean time (shift 1 s; an unsolved run counts as 600 s):

<!-- results:start -->
| m | Branch-and-cut, 1 thread | Branch-and-cut, 8 threads | PathWyse `PWDefault` | PathWyse `PWBucket` |
|---|---|---|---|---|
| 1 | 9, 27.0 s | 9, 17.0 s | 9, 4.4 s | 9, 3.0 s |
| 2 | 9, 25.9 s | 10, 18.4 s | 9, 8.6 s | 10, 6.4 s |
| 5 | 9, 28.4 s | 10, 20.8 s | 9, 18.0 s | 8, 29.1 s |
| 10 | 9, 28.7 s | 9, 20.3 s | 7, 38.6 s | 5, 56.5 s |
<!-- results:end -->

The branch-and-cut's time hardly moves with m, while labeling slows down as
each row adds a resource. At m = 1 and 2 labeling is the faster method. At
m = 5, `PWDefault` is a little faster than the eight-thread branch-and-cut
(18.0 s against 20.8 s), which solves one more. At m = 10, the branch-and-cut
is faster on either thread count and solves the most. Eight threads make it
1.4 to 1.6 times faster than one; 16 threads, and 32 with SMT, were no faster
than eight in an earlier run of the same instances
([#190](https://github.com/spoorendonk/cptp/issues/190)). Every instance that two or more of them solve
gets the same objective from each. The solvers
fail mostly on different instances. The branch-and-cut fails only on
M-n151-k12_a: on one thread at every m, and on eight at m = 1 and 10.
`PWDefault` solves that instance at every m, in about 1 s at m = 1. Both
PathWyse algorithms fail on B-n57-k7-20 at every m except `PWBucket` at m = 2,
and the branch-and-cut solves it in 1 to 25 s at every m.

This is not a benchmark, and not a rerun of the preprint's 76 SPPRCLIB and
Roberti Set 3 instances. It covers 10 base instances: six from
SPPRCLIB (B-n45-k6-54, A-n54-k7-149, B-n57-k7-20, P-n76-k4-41, E-n101-k8-291,
M-n151-k12-15) and four from Roberti (E-n76-k10_a, P-n101-k4_a, E-n101-k14_b,
M-n151-k12_a), each with its `multicap/` versions. The limit is 600 s: the
branch-and-cut's own time limit, while PathWyse, whose timer is off in its
shipped settings, is stopped at 610 s (every run it solved finished within
600 s, the slowest in 363 s). Every
run had one AMD Ryzen 9 3950X to itself: the one-thread branch-and-cut on one
physical core, the eight-thread one on eight, and PathWyse on two. HiGHS's
parallel tree search is not deterministic, so each eight-thread time is one
sample. The branch-and-cut ran at 63da3a1 (2026-11-30), with HiGHS 1.16.0,
after [#197](https://github.com/spoorendonk/cptp/issues/197) began handing the
LP-guided heuristic HiGHS's incumbent. A one-thread race against the commit
before #197, on the m = 1 and 2 instances, found the same solves, the same
objective and node count on every solved instance, and times within noise
([#198](https://github.com/spoorendonk/cptp/issues/198)). The instance
readers changed after 63da3a1 and the table was not rerun for that. The
branch-and-cut's rows (#198) are in
[`benchmarks/multicap-bc.csv`](https://github.com/spoorendonk/cptp/blob/main/benchmarks/multicap-bc.csv).
PathWyse does not depend on the branch-and-cut's code, so its columns were
not rerun: they are from 2026-11-29, on the same machine
([#192](https://github.com/spoorendonk/cptp/issues/192)), in
[`multicap-PWDefault.csv`](https://github.com/spoorendonk/cptp/blob/main/benchmarks/multicap-PWDefault.csv)
and
[`multicap-PWBucket.csv`](https://github.com/spoorendonk/cptp/blob/main/benchmarks/multicap-PWBucket.csv).

## One capacity row: the comparison with labeling

The preprint compares the branch-and-cut with PathWyse, a labeling
(dynamic-programming) solver, on SPPRCLIB and Roberti Set 3: PathWyse solved
71 of 76 instances and the branch-and-cut 69, with shifted geometric mean times
of 3.66 s and 31.10 s respectively; the branch-and-cut solved all five
instances PathWyse did not. That comparison used a PathWyse of about version 0.2.0, against the
branch-and-cut before the fixes below. PathWyse 1.1.0 reports itself 26.7x
faster on SPPRCLIB (`PWBucket` 1.1.0 against `PWDefault` 1.0.0), so on one
capacity row, labeling is the faster method.
[#147](https://github.com/spoorendonk/cptp/issues/147) pins PathWyse 1.1.0;
[#198](https://github.com/spoorendonk/cptp/issues/198) (branch-and-cut) and
[#192](https://github.com/spoorendonk/cptp/issues/192) (PathWyse) hold the
multi-capacity runs above.

## Known issues in earlier results

Two bugs, both present since the first commit (5dcf2b2, 2026-03-10), could cut
off an optimal solution and so report a suboptimal objective as optimal:

- **Reduced-cost fixing ([#114](https://github.com/spoorendonk/cptp/issues/114)).**
  The fixing test built an edge's bound on z_LP where the Lagrangian bound needs
  the base z_LP − rc·x\*, so it could fix out edges the optimum uses. RC fixing
  is on by default (`rc_fixing=adaptive`). Fixed in cf191b2.
- **Labeling bounds ([#111](https://github.com/spoorendonk/cptp/issues/111)).**
  The scalar labeling queued labels by their index in a node's list, and
  dominance pruning shifted those indices, so a live label could go unextended.
  The bounds then came out too high, which the edge/node elimination and the
  in-tree RC fixing trust. Fixed in 4cc1ee4.

Every result produced before cf191b2 (2026-11-12) may therefore hold wrong
optima. That includes the table below, every version of
[`benchmarks/cptp.csv`](https://github.com/spoorendonk/cptp/blob/main/benchmarks/cptp.csv) and
[`benchmarks/ablation.csv`](https://github.com/spoorendonk/cptp/blob/main/benchmarks/ablation.csv), the v0.1.0 and v0.2.0
releases, and the tables of the preprint (arXiv v1, 2026-07-05). They have not
been rerun. Regenerate any result you rely on from cf191b2 or later, the first
commit with both fixes.

A third bug left SPI without its all-pairs bounds
([#156](https://github.com/spoorendonk/cptp/issues/156)): the propagator moved
them out of the bridge before the solve, so the SPI separator always saw an
empty matrix and returned no cut. **Every result produced with
`enable_spi=true` before the fix ran without SPI**, the `spi_on` rows of
`benchmarks/ablation.csv` included (their `spi_cuts` are 0, or empty where the
run left no stats); `spi_on` vs `spi_off` measured nothing about SPI.

**Earlier results, before the fixes (may hold wrong optima).** The preprint
reports these instances proven optimal within 3600 s each, with HiGHS v1.15.0:

| Set | Instances | Solved | Rate |
|---|--:|--:|--:|
| SPPRCLIB (45–262 nodes) | 45 | 45 | 100% |
| Roberti Set 3 (45–200 nodes) | 31 | 24 | 77% |

The per-instance rows are in `benchmarks/cptp.csv`, and the per-component
ablation (SEC only, capacity cuts, comb/RGLM, reduced-cost fixing and SPI on
and off) in `benchmarks/ablation.csv`. [`benchmarks/`](https://github.com/spoorendonk/cptp/tree/main/benchmarks) holds the
scripts that produce them: `run_benchmarks.sh`, `run_ablation.sh`, and
`run_pathwyse_reference.sh` with `compare_pathwyse.sh` for the PathWyse
comparison.
