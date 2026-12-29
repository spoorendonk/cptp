#include "sep/edge_row_cuts.h"

#include "core/problem.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <queue>
#include <set>
#include <utility>

namespace cptp::sep {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

/// Slack in comparisons with a limit: a route is too long only above L plus
/// this, and a node stays in W(P) up to it, so rounding never makes a cut
/// cut off a route that fits.
double limit_slack(double limit) {
    return 1e-9 * (1.0 + std::abs(limit));
}

/// delta(src, v) for every v: the least l(pi) + a(V(pi)) over src-v paths.
std::vector<double> row_distances(const Problem& prob, const EdgeResourceRow& row, int32_t src) {
    const auto& graph = prob.graph();
    std::vector<double> dist(static_cast<size_t>(prob.num_nodes()), kInf);
    using Entry = std::pair<double, int32_t>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<>> queue;
    dist[src] = row.node_amounts[src];
    queue.emplace(dist[src], src);
    while (!queue.empty()) {
        const auto [d, u] = queue.top();
        queue.pop();
        if (d > dist[u]) {
            continue;
        }
        for (auto e : graph.incident_edges(u)) {
            const int32_t w = graph.other_endpoint(e, u);
            const double nd = d + row.edge_amounts[e] + row.node_amounts[w];
            if (nd < dist[w]) {
                dist[w] = nd;
                queue.emplace(nd, w);
            }
        }
    }
    return dist;
}

bool is_terminal(const Problem& prob, int32_t v) {
    return v == prob.source() || v == prob.target();
}

/// One edge {terminal, v} per node v, -1 where there is none.
std::vector<int32_t> edges_to(const Problem& prob, int32_t terminal) {
    const auto& graph = prob.graph();
    std::vector<int32_t> to(static_cast<size_t>(prob.num_nodes()), -1);
    for (auto e : graph.incident_edges(terminal)) {
        const int32_t v = graph.other_endpoint(e, terminal);
        if (v != terminal && to[v] < 0) {
            to[v] = e;
        }
    }
    return to;
}

/// The amounts of P's edges and nodes.
double path_amount(const EdgeResourceRow& row, std::span<const int32_t> nodes,
                   std::span<const int32_t> edges) {
    double amount = 0.0;
    for (int32_t e : edges) {
        amount += row.edge_amounts[e];
    }
    for (int32_t v : nodes) {
        amount += row.node_amounts[v];
    }
    return amount;
}

double violation(const Cut& cut, const SeparationContext& ctx) {
    const auto n = static_cast<int32_t>(ctx.y_values.size());
    double activity = 0.0;
    for (int32_t j = 0; j < cut.size(); ++j) {
        const int32_t idx = cut.indices[j];
        const double value = (idx >= ctx.y_offset && idx < ctx.y_offset + n)
                                 ? ctx.y_values[idx - ctx.y_offset]
                                 : ctx.x_values[idx - ctx.x_offset];
        activity += cut.values[j] * value;
    }
    return activity - cut.rhs;
}

/// Calls visit(nodes, edges) once per start with the greedy path from it:
/// from each node off the terminals with y > tol, repeatedly the edge with
/// the largest x > tol (the first in incidence order on ties) from the path's
/// end to a node off the path and off the terminals.
template <typename Visit>
void greedy_paths(const SeparationContext& ctx, Visit&& visit) {
    const auto& prob = ctx.problem;
    const auto& graph = prob.graph();
    const int32_t n = prob.num_nodes();
    std::vector<char> on_path(static_cast<size_t>(n), 0);
    std::vector<int32_t> nodes;
    std::vector<int32_t> edges;
    for (int32_t start = 0; start < n; ++start) {
        if (is_terminal(prob, start) || ctx.y_values[start] <= ctx.tol) {
            continue;
        }
        if (ctx.past_deadline()) {
            return;
        }
        nodes.assign(1, start);
        edges.clear();
        on_path[start] = 1;
        while (true) {
            const int32_t u = nodes.back();
            int32_t best_edge = -1;
            double best_x = ctx.tol;
            for (auto e : graph.incident_edges(u)) {
                const int32_t w = graph.other_endpoint(e, u);
                if (w == u || on_path[w] != 0 || is_terminal(prob, w)) {
                    continue;
                }
                if (ctx.x_values[e] > best_x) {
                    best_x = ctx.x_values[e];
                    best_edge = e;
                }
            }
            if (best_edge < 0) {
                break;
            }
            const int32_t w = graph.other_endpoint(best_edge, u);
            edges.push_back(best_edge);
            nodes.push_back(w);
            on_path[w] = 1;
        }
        visit(std::span<const int32_t>(nodes), std::span<const int32_t>(edges));
        for (int32_t v : nodes) {
            on_path[v] = 0;
        }
    }
}

/// A cut's indices and values, sorted, with its rhs: equal keys, equal cuts.
std::vector<double> cut_key(const Cut& cut) {
    std::vector<std::pair<int32_t, double>> terms;
    terms.reserve(static_cast<size_t>(cut.size()));
    for (int32_t j = 0; j < cut.size(); ++j) {
        terms.emplace_back(cut.indices[j], cut.values[j]);
    }
    std::ranges::sort(terms);
    std::vector<double> key;
    key.reserve(2 * terms.size() + 1);
    for (const auto& [idx, value] : terms) {
        key.push_back(static_cast<double>(idx));
        key.push_back(value);
    }
    key.push_back(cut.rhs);
    return key;
}

/// Keeps `best` if violated by > tol and not kept before.
void keep_if_new(std::optional<Cut>& best, double tol, std::set<std::vector<double>>& seen,
                 std::vector<Cut>& cuts) {
    if (best && best->violation > tol && seen.insert(cut_key(*best)).second) {
        cuts.push_back(std::move(*best));
    }
    best.reset();
}

/// Replaces `best` with `cut` if it is more violated.
void take_if_better(std::optional<Cut> cut, const SeparationContext& ctx,
                    std::optional<Cut>& best) {
    if (!cut) {
        return;
    }
    cut->violation = violation(*cut, ctx);
    if (!best || cut->violation > best->violation) {
        best = std::move(cut);
    }
}

}  // namespace

std::vector<EdgeRowCutRow> edge_row_cut_rows(const Problem& prob) {
    std::vector<EdgeRowCutRow> rows;
    for (const auto& row : prob.edge_rows()) {
        if (row.limit >= kNoEdgeRowLimit) {
            continue;
        }
        EdgeRowCutRow cut_row;
        cut_row.row = &row;
        cut_row.from_source = row_distances(prob, row, prob.source());
        cut_row.from_target =
            prob.is_tour() ? cut_row.from_source : row_distances(prob, row, prob.target());
        rows.push_back(std::move(cut_row));
    }
    return rows;
}

std::optional<Cut> cycle_cover_cut(const Problem& prob, const EdgeRowCutRow& row,
                                   std::span<const int32_t> nodes, std::span<const int32_t> edges,
                                   int32_t head_edge, int32_t tail_edge,
                                   std::span<const double> y_values, int32_t x_offset,
                                   int32_t y_offset) {
    const auto& r = *row.row;
    const bool tour = prob.is_tour();
    const auto k = static_cast<int32_t>(nodes.size());
    if (k < (tour ? 2 : 1) ||
        std::ranges::any_of(nodes, [&](int32_t v) { return is_terminal(prob, v); })) {
        return std::nullopt;
    }
    const int32_t s = prob.source();
    const int32_t t = prob.target();
    // amt(C): P, its two closing edges and the terminals (one on a tour).
    double amount = path_amount(r, nodes, edges) + r.edge_amounts[head_edge] +
                    r.edge_amounts[tail_edge] + r.node_amounts[s];
    if (!tour) {
        amount += r.node_amounts[t];
    }
    if (amount <= r.limit + limit_slack(r.limit)) {
        return std::nullopt;
    }

    Cut cut;
    for (int32_t e : edges) {
        cut.indices.push_back(x_offset + e);
        cut.values.push_back(1.0);
    }
    cut.indices.push_back(x_offset + head_edge);
    cut.values.push_back(1.0);
    cut.indices.push_back(x_offset + tail_edge);
    cut.values.push_back(1.0);
    cut.rhs = 0.0;

    // On a tour, x(C) - y(V(P)) <= 0 cuts off the 2-node tour 0-v-0 over C's
    // depot edge at v (x(C) = 2, y(V(P)) = 1), so it needs those to break
    // the row; else drop an h from y(V(P)) and add y_0 = 1 to the rhs.
    int32_t h = -1;
    if (tour) {
        const auto fits_two_node = [&](int32_t e, int32_t v) {
            return 2.0 * r.edge_amounts[e] + r.node_amounts[s] + r.node_amounts[v] <=
                   r.limit + limit_slack(r.limit);
        };
        const bool head_fits = fits_two_node(head_edge, nodes.front());
        const bool tail_fits = fits_two_node(tail_edge, nodes.back());
        if (head_fits || tail_fits) {
            double best_y = -kInf;
            for (int32_t j = 0; j < k; ++j) {
                if ((j == 0 && head_fits) || (j == k - 1 && tail_fits)) {
                    continue;
                }
                if (y_values[nodes[j]] > best_y) {
                    best_y = y_values[nodes[j]];
                    h = nodes[j];
                }
            }
            if (h < 0) {
                return std::nullopt;
            }
            cut.rhs = 1.0;
        }
    }
    for (int32_t v : nodes) {
        if (v != h) {
            cut.indices.push_back(y_offset + v);
            cut.values.push_back(-1.0);
        }
    }
    return cut;
}

namespace {

/// path_inequality_cut, with on_path(v) true for exactly the nodes of P.
template <typename OnPath>
std::optional<Cut> path_inequality_cut_on(const Problem& prob, const EdgeRowCutRow& row,
                                          std::span<const int32_t> nodes,
                                          std::span<const int32_t> edges, int32_t x_offset,
                                          int32_t y_offset, OnPath&& on_path) {
    const auto& r = *row.row;
    const auto& graph = prob.graph();
    const auto k = static_cast<int32_t>(nodes.size());
    if (k < 2 || std::ranges::any_of(nodes, [&](int32_t v) { return is_terminal(prob, v); })) {
        return std::nullopt;
    }
    const int32_t first = nodes.front();
    const int32_t last = nodes.back();
    // The amounts every route that runs P and leaves i_k for v has at least,
    // besides l_{i_k v} + min(...): P, less a_{i_1}, which delta(., i_1)
    // counts again, and on a tour a_0, which both deltas count.
    double base = path_amount(r, nodes, edges) - r.node_amounts[first];
    if (prob.is_tour()) {
        base -= r.node_amounts[prob.source()];
    }
    const double limit = r.limit + limit_slack(r.limit);

    Cut cut;
    for (int32_t e : edges) {
        cut.indices.push_back(x_offset + e);
        cut.values.push_back(1.0);
    }
    for (int32_t j = 1; j + 1 < k; ++j) {
        cut.indices.push_back(y_offset + nodes[j]);
        cut.values.push_back(-1.0);
    }
    for (auto e : graph.incident_edges(last)) {
        const int32_t v = graph.other_endpoint(e, last);
        if (v == last || on_path(v)) {
            continue;
        }
        const double rest = std::min(row.from_target[v] + row.from_source[first],
                                     row.from_source[v] + row.from_target[first]);
        if (base + r.edge_amounts[e] + rest <= limit) {
            cut.indices.push_back(x_offset + e);
            cut.values.push_back(-1.0);
        }
    }
    cut.rhs = 0.0;
    return cut;
}

}  // namespace

std::optional<Cut> path_inequality_cut(const Problem& prob, const EdgeRowCutRow& row,
                                       std::span<const int32_t> nodes,
                                       std::span<const int32_t> edges, int32_t x_offset,
                                       int32_t y_offset) {
    std::vector<char> on_path(static_cast<size_t>(prob.num_nodes()), 0);
    for (int32_t v : nodes) {
        on_path[v] = 1;
    }
    return path_inequality_cut_on(prob, row, nodes, edges, x_offset, y_offset,
                                  [&](int32_t v) { return on_path[v] != 0; });
}

CycleCoverSeparator::CycleCoverSeparator(const Problem& prob)
    : rows_(edge_row_cut_rows(prob)),
      to_source_(edges_to(prob, prob.source())),
      to_target_(edges_to(prob, prob.target())) {}

std::vector<Cut> CycleCoverSeparator::separate(const SeparationContext& ctx) {
    std::vector<Cut> cuts;
    if (rows_.empty()) {
        return cuts;
    }
    const bool tour = ctx.problem.is_tour();
    std::set<std::vector<double>> seen;
    std::vector<int32_t> rev_nodes;
    std::vector<int32_t> rev_edges;
    greedy_paths(ctx, [&](std::span<const int32_t> nodes, std::span<const int32_t> edges) {
        const auto len = static_cast<int32_t>(nodes.size());
        // The path reversed: its prefix of j nodes reversed is its suffix.
        rev_nodes.assign(nodes.rbegin(), nodes.rend());
        rev_edges.assign(edges.rbegin(), edges.rend());
        for (const auto& row : rows_) {
            std::optional<Cut> best;
            for (int32_t j = 1; j <= len; ++j) {
                const auto prefix = nodes.first(static_cast<size_t>(j));
                const auto prefix_edges = edges.first(static_cast<size_t>(j - 1));
                const int32_t first = prefix.front();
                const int32_t last = prefix.back();
                if (tour) {
                    if (j >= 2 && to_source_[first] >= 0 && to_source_[last] >= 0) {
                        take_if_better(cycle_cover_cut(ctx.problem, row, prefix, prefix_edges,
                                                       to_source_[first], to_source_[last],
                                                       ctx.y_values, ctx.x_offset, ctx.y_offset),
                                       ctx, best);
                    }
                    continue;
                }
                if (to_source_[first] >= 0 && to_target_[last] >= 0) {
                    take_if_better(
                        cycle_cover_cut(ctx.problem, row, prefix, prefix_edges, to_source_[first],
                                        to_target_[last], ctx.y_values, ctx.x_offset, ctx.y_offset),
                        ctx, best);
                }
                if (to_source_[last] >= 0 && to_target_[first] >= 0) {
                    const auto rev =
                        std::span<const int32_t>(rev_nodes).last(static_cast<size_t>(j));
                    const auto rev_e =
                        std::span<const int32_t>(rev_edges).last(static_cast<size_t>(j - 1));
                    take_if_better(cycle_cover_cut(ctx.problem, row, rev, rev_e, to_source_[last],
                                                   to_target_[first], ctx.y_values, ctx.x_offset,
                                                   ctx.y_offset),
                                   ctx, best);
                }
            }
            keep_if_new(best, ctx.tol, seen, cuts);
        }
    });
    return cuts;
}

PathInequalitySeparator::PathInequalitySeparator(const Problem& prob)
    : rows_(edge_row_cut_rows(prob)) {}

std::vector<Cut> PathInequalitySeparator::separate(const SeparationContext& ctx) {
    std::vector<Cut> cuts;
    if (rows_.empty()) {
        return cuts;
    }
    std::set<std::vector<double>> seen;
    // position[v]: v's place on the current greedy path, -1 off it.
    std::vector<int32_t> position(static_cast<size_t>(ctx.problem.num_nodes()), -1);
    std::vector<int32_t> rev_nodes;
    std::vector<int32_t> rev_edges;
    greedy_paths(ctx, [&](std::span<const int32_t> nodes, std::span<const int32_t> edges) {
        const auto len = static_cast<int32_t>(nodes.size());
        for (int32_t j = 0; j < len; ++j) {
            position[nodes[j]] = j;
        }
        rev_nodes.assign(nodes.rbegin(), nodes.rend());
        rev_edges.assign(edges.rbegin(), edges.rend());
        for (const auto& row : rows_) {
            std::optional<Cut> best;
            for (int32_t j = 2; j <= len; ++j) {
                // The prefix of j nodes, leaving from its last node or,
                // reversed, from the start.
                const auto in_prefix = [&](int32_t v) {
                    return position[v] >= 0 && position[v] < j;
                };
                const auto count = static_cast<size_t>(j);
                take_if_better(path_inequality_cut_on(ctx.problem, row, nodes.first(count),
                                                      edges.first(count - 1), ctx.x_offset,
                                                      ctx.y_offset, in_prefix),
                               ctx, best);
                take_if_better(
                    path_inequality_cut_on(ctx.problem, row,
                                           std::span<const int32_t>(rev_nodes).last(count),
                                           std::span<const int32_t>(rev_edges).last(count - 1),
                                           ctx.x_offset, ctx.y_offset, in_prefix),
                    ctx, best);
            }
            keep_if_new(best, ctx.tol, seen, cuts);
        }
        for (int32_t v : nodes) {
            position[v] = -1;
        }
    });
    return cuts;
}

}  // namespace cptp::sep
