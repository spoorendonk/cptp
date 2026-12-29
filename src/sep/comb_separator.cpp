#include "sep/comb_separator.h"

#include "core/problem.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <set>
#include <utility>
#include <vector>

namespace cptp::sep {

// Comb (blossom) separation, issue #218.
//
// Inequality. A comb has a handle H and an odd number t >= 3 of node-disjoint
// teeth, each a single edge e_j with one end in H and one outside. In the
// node-coupled CPTP form (eq. (13) of the cptp preprint, arXiv:2607.04497;
// the 2-matching/comb inequalities (12)-(13) of Jepsen et al. 2014, after
// Bauer 1997) it reads
//
//     x(E(H)) + sum_j x(e_j) - y(H) <= (t - 1) / 2.
//
// It is valid for every tour: x(E(H)) - y(H) = -x(delta(H)) / 2 by the degree
// rows, sum_j x(e_j) <= x(delta(H)), and x(delta(H)) is even. This also holds
// for 2-node depot tours (a depot tooth at 2) and for s-t paths once s and t
// are merged into one node (below).
//
// Separation heuristic. Jepsen et al. (2014, Sect. 4.1) adapt Procedure 5.3 of
// Padberg & Rinaldi (1990) via Bauer, Linderoth & Savelsbergh (2002), neither
// of which states it in openly available form. We therefore use the extended
// Padberg-Hong odd-component heuristic for cycle problems with node variables
// ("EPH") of Kobeaga, Merino & Lozano, "A revisited branch-and-cut algorithm
// for large-scale orienteering problems" (EJOR 2024, arXiv:2011.02743,
// Sect. 4.2.2), following their reference code (gkobeaga/op-solver,
// src/cp/exact/bac/cut/comb/blossom_fast.c):
//
//   1. The levels are the distinct values of y over the support nodes, in
//      non-increasing order.
//   2. For each level, for each node v of the level not yet in a component of
//      this level, the candidate handle H is the connected component of v in
//      the graph of edges with 0 < x_e < y_v (Padberg-Hong's fractional graph
//      G_{1/2}, scaled to the level).
//   3. The teeth are the edges of delta(H) with x_e >= y_v.
//   4. If there are more than two teeth, clean them up: an inside node hit by
//      two teeth leaves H, and an outside node hit by two teeth (whose inside
//      node stays) joins H; the teeth are then recomputed by step 3. Repeat
//      until no change, for at most 10 rounds (the reference's depth limit).
//   5. A stable handle with |H| >= 3 and an odd number t >= 3 of teeth is a
//      comb; it is emitted when the LP point violates it.
//
// The reference also registers handles with fewer than three teeth as SEC
// candidates; the SEC separator covers those here, so they are not emitted.
//
// s-t paths. The two terminals are merged into one node m (the source), which
// turns every s-t path into a cycle through m: the s-t edge becomes a loop and
// is dropped, the edges s-v and v-t become one edge m-v whose value is their
// sum, and y_m = y_s (fixed to 1, as y_t). The heuristic runs on that merged
// graph, and each merged edge in the cut carries both of its originals.

namespace {

// Tolerances of the reference code (SOLVER_ZEROPLUS, SOLVER_ONEMINUS).
constexpr double kZeroPlus = 1e-7;
constexpr double kOneMinus = 0.9999999;
// The reference's limit on tooth clean-up rounds.
constexpr int kMaxCleanupRounds = 10;

// An edge of the (terminal-merged) graph: a, b are merged node ids and
// `originals` the one or two edges of the problem graph it stands for.
struct MergedEdge {
    int32_t a;
    int32_t b;
    double x;
    std::vector<int32_t> originals;
};

struct MergedGraph {
    std::vector<MergedEdge> edges;
    // Support adjacency (edges with x > tol): adj[v] = merged edge ids.
    std::vector<std::vector<int32_t>> adj;
};

MergedGraph build_merged_graph(const SeparationContext& ctx, int32_t merged_away,
                               int32_t merge_into) {
    const auto& graph = ctx.problem.graph();
    const int32_t n = ctx.problem.num_nodes();
    auto rep = [&](int32_t v) { return v == merged_away ? merge_into : v; };

    MergedGraph mg;
    // Edges m-v already created, by v (only needed when merging).
    std::vector<int32_t> edge_to_merged(merged_away >= 0 ? n : 0, -1);
    for (auto e : graph.edges()) {
        const int32_t a = rep(graph.edge_source(e));
        const int32_t b = rep(graph.edge_target(e));
        if (a == b) {
            continue;  // the s-t edge, a loop once the terminals are merged
        }
        if (merged_away >= 0 && (a == merge_into || b == merge_into)) {
            const int32_t other = a == merge_into ? b : a;
            if (edge_to_merged[other] >= 0) {
                auto& me = mg.edges[edge_to_merged[other]];
                me.x += ctx.x_values[e];
                me.originals.push_back(e);
                continue;
            }
            edge_to_merged[other] = static_cast<int32_t>(mg.edges.size());
        }
        mg.edges.push_back({a, b, ctx.x_values[e], {e}});
    }

    mg.adj.assign(n, {});
    for (size_t k = 0; k < mg.edges.size(); ++k) {
        const auto& me = mg.edges[k];
        if (me.x > ctx.tol) {
            mg.adj[me.a].push_back(static_cast<int32_t>(k));
            mg.adj[me.b].push_back(static_cast<int32_t>(k));
        }
    }
    return mg;
}

// Step 3: the support edges leaving H with x_e >= yval.
std::vector<int32_t> grow_teeth(const MergedGraph& mg, const std::vector<int32_t>& handle,
                                const std::vector<char>& in_handle, double yval) {
    std::vector<int32_t> teeth;
    for (int32_t v : handle) {
        for (int32_t k : mg.adj[v]) {
            const auto& me = mg.edges[k];
            const int32_t other = me.a == v ? me.b : me.a;
            if (!in_handle[other] && me.x >= yval * kOneMinus) {
                teeth.push_back(k);
            }
        }
    }
    return teeth;
}

}  // namespace

std::vector<Cut> CombSeparator::separate(const SeparationContext& ctx) {
    const auto& prob = ctx.problem;
    const int32_t n = prob.num_nodes();
    const bool merge_terminals = !prob.is_tour() && prob.target() != prob.source();
    const int32_t merged_away = merge_terminals ? prob.target() : -1;
    const int32_t merge_into = prob.source();

    const MergedGraph mg = build_merged_graph(ctx, merged_away, merge_into);

    // Step 1: support nodes by non-increasing y, grouped into levels.
    std::vector<int32_t> order;
    for (int32_t v = 0; v < n; ++v) {
        if (v != merged_away && !mg.adj[v].empty() && ctx.y_values[v] > ctx.tol) {
            order.push_back(v);
        }
    }
    std::ranges::stable_sort(
        order, [&](int32_t a, int32_t b) { return ctx.y_values[a] > ctx.y_values[b]; });
    std::vector<std::vector<int32_t>> levels;
    for (size_t i = 0; i < order.size(); ++i) {
        if (i == 0 || std::abs(ctx.y_values[order[i - 1]] - ctx.y_values[order[i]]) > kZeroPlus) {
            levels.emplace_back();
        }
        levels.back().push_back(order[i]);
    }

    std::vector<Cut> cuts;
    std::set<std::pair<std::vector<int32_t>, std::vector<int32_t>>> seen;
    std::vector<char> in_handle(n, 0);
    std::vector<int32_t> comp(n, 0);
    std::vector<int32_t> hit(n, 0);
    std::vector<char> del(n, 0);
    std::vector<char> add(n, 0);

    auto emit = [&](std::vector<int32_t> handle, std::vector<int32_t> teeth) {
        std::ranges::sort(handle);
        std::ranges::sort(teeth);
        if (!seen.emplace(handle, teeth).second) {
            return;
        }
        std::ranges::fill(in_handle, 0);
        for (int32_t v : handle) {
            in_handle[v] = 1;
        }

        Cut cut;
        double lhs = 0.0;
        for (const auto& me : mg.edges) {
            if (in_handle[me.a] && in_handle[me.b]) {
                lhs += me.x;
                for (int32_t e : me.originals) {
                    cut.indices.push_back(ctx.x_offset + e);
                    cut.values.push_back(1.0);
                }
            }
        }
        for (int32_t k : teeth) {
            lhs += mg.edges[k].x;
            for (int32_t e : mg.edges[k].originals) {
                cut.indices.push_back(ctx.x_offset + e);
                cut.values.push_back(1.0);
            }
        }
        for (int32_t v : handle) {
            lhs -= ctx.y_values[v];
            cut.indices.push_back(ctx.y_offset + v);
            cut.values.push_back(-1.0);
        }
        const auto t = static_cast<double>(teeth.size());
        cut.rhs = (t - 1.0) / 2.0;
        cut.violation = lhs - cut.rhs;
        if (cut.violation > ctx.tol) {
            cuts.push_back(std::move(cut));
        }
    };

    for (const auto& level : levels) {
        std::ranges::fill(comp, 0);
        int32_t label = 0;
        for (int32_t start : level) {
            if (comp[start] != 0) {
                continue;
            }
            if (ctx.past_deadline()) {
                return cuts;
            }
            const double yval = ctx.y_values[start];

            // Step 2: component of `start` over edges with 0 < x_e < yval.
            ++label;
            std::vector<int32_t> handle{start};
            comp[start] = label;
            for (size_t qi = 0; qi < handle.size(); ++qi) {
                const int32_t u = handle[qi];
                for (int32_t k : mg.adj[u]) {
                    const auto& me = mg.edges[k];
                    if (me.x > kZeroPlus && me.x < kOneMinus * yval) {
                        const int32_t w = me.a == u ? me.b : me.a;
                        if (comp[w] == 0) {
                            comp[w] = label;
                            handle.push_back(w);
                        }
                    }
                }
            }

            std::ranges::fill(in_handle, 0);
            for (int32_t v : handle) {
                in_handle[v] = 1;
            }
            std::vector<int32_t> teeth = grow_teeth(mg, handle, in_handle, yval);
            if (teeth.size() <= 2) {
                continue;
            }

            // Step 4: clean up intersecting teeth.
            for (int round = 0; round < kMaxCleanupRounds; ++round) {
                auto inside = [&](int32_t k) {
                    return in_handle[mg.edges[k].a] ? mg.edges[k].a : mg.edges[k].b;
                };
                auto outside = [&](int32_t k) {
                    return in_handle[mg.edges[k].a] ? mg.edges[k].b : mg.edges[k].a;
                };
                bool changed = false;
                for (int32_t k : teeth) {
                    const int32_t in = inside(k);
                    if (hit[in] != 0) {
                        del[in] = 1;
                        changed = true;
                    } else {
                        hit[in] = 1;
                    }
                }
                for (int32_t k : teeth) {
                    if (!del[inside(k)]) {
                        const int32_t out = outside(k);
                        if (hit[out] != 0) {
                            add[out] = 1;
                            changed = true;
                        } else {
                            hit[out] = 1;
                        }
                    }
                }

                std::vector<int32_t> new_handle;
                for (int32_t v : handle) {
                    if (!del[v]) {
                        new_handle.push_back(v);
                    }
                }
                for (int32_t k : teeth) {
                    const int32_t out = outside(k);
                    if (add[out]) {
                        new_handle.push_back(out);
                        add[out] = 0;  // once, even when several teeth reach it
                    }
                }
                for (int32_t k : teeth) {
                    hit[inside(k)] = 0;
                    hit[outside(k)] = 0;
                    del[inside(k)] = 0;
                }

                for (int32_t v : handle) {
                    in_handle[v] = 0;
                }
                for (int32_t v : new_handle) {
                    in_handle[v] = 1;
                }
                handle = std::move(new_handle);
                teeth = grow_teeth(mg, handle, in_handle, yval);

                if (!changed) {
                    // Step 5.
                    if (handle.size() >= 3 && teeth.size() >= 3 && teeth.size() % 2 == 1) {
                        emit(handle, teeth);
                    }
                    break;
                }
            }
        }
    }

    return cuts;
}

}  // namespace cptp::sep
