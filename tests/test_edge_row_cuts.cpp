// Cuts of the edge resource rows: cycle cover and path inequalities (#249),
// and capacity cuts on the node row each implies (#250).

#include "core/digraph.h"
#include "core/gomory_hu.h"
#include "core/problem.h"
#include "model/model.h"
#include "sep/capacity_rows.h"
#include "sep/cut.h"
#include "sep/edge_row_cuts.h"
#include "sep/multistar_separator.h"
#include "sep/rci_separator.h"
#include "sep/rglm_separator.h"
#include "sep/separation_context.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <span>
#include <string>
#include <utility>
#include <vector>

using Catch::Matchers::WithinAbs;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

/// A tour or s-t path as the model's columns.
struct Route {
    std::vector<double> x;
    std::vector<double> y;
};

double row_activity(const cptp::EdgeResourceRow& row, const Route& r) {
    double activity = 0.0;
    for (size_t e = 0; e < r.x.size(); ++e) {
        activity += row.edge_amounts[e] * r.x[e];
    }
    for (size_t i = 0; i < r.y.size(); ++i) {
        activity += row.node_amounts[i] * r.y[i];
    }
    return activity;
}

bool fits_rows(const cptp::Problem& prob, const Route& r) {
    return std::ranges::all_of(prob.edge_rows(), [&](const cptp::EdgeResourceRow& row) {
        return row_activity(row, r) <= row.limit + 1e-9;
    });
}

/// Every tour from the depot, two-node tours over one edge twice included,
/// or every simple s-t path, each once per direction. Capacity rows are not
/// checked: the cuts come from the edge rows alone.
std::vector<Route> all_routes(const cptp::Problem& prob) {
    const auto& g = prob.graph();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    std::vector<Route> routes;
    Route route;
    route.x.assign(static_cast<size_t>(prob.num_edges()), 0.0);
    route.y.assign(static_cast<size_t>(prob.num_nodes()), 0.0);
    route.y[source] = 1.0;
    int32_t edges_used = 0;
    auto extend = [&](auto&& self, int32_t u) -> void {
        if (!prob.is_tour() && u == target) {
            routes.push_back(route);
            return;
        }
        for (auto e : g.incident_edges(u)) {
            const int32_t w = g.other_endpoint(e, u);
            if (prob.is_tour() && w == source) {
                if (edges_used == 0 || (edges_used == 1 && route.x[e] == 0.0)) {
                    continue;
                }
                route.x[e] += 1.0;
                routes.push_back(route);
                route.x[e] -= 1.0;
                continue;
            }
            if (route.y[w] != 0.0 || w == source) {
                continue;
            }
            route.x[e] = 1.0;
            route.y[w] = 1.0;
            ++edges_used;
            self(self, w);
            --edges_used;
            route.y[w] = 0.0;
            route.x[e] = 0.0;
        }
    };
    extend(extend, source);
    return routes;
}

/// Calls visit(nodes, edges) for every simple path off the terminals, one
/// node or more, once per direction.
template <typename Visit>
void all_paths(const cptp::Problem& prob, Visit&& visit) {
    const auto& g = prob.graph();
    const int32_t n = prob.num_nodes();
    std::vector<char> on(static_cast<size_t>(n), 0);
    std::vector<int32_t> nodes;
    std::vector<int32_t> edges;
    const auto terminal = [&](int32_t v) { return v == prob.source() || v == prob.target(); };
    auto extend = [&](auto&& self) -> void {
        visit(std::span<const int32_t>(nodes), std::span<const int32_t>(edges));
        const int32_t u = nodes.back();
        for (auto e : g.incident_edges(u)) {
            const int32_t w = g.other_endpoint(e, u);
            if (on[w] != 0 || terminal(w)) {
                continue;
            }
            on[w] = 1;
            nodes.push_back(w);
            edges.push_back(e);
            self(self);
            edges.pop_back();
            nodes.pop_back();
            on[w] = 0;
        }
    };
    for (int32_t start = 0; start < n; ++start) {
        if (terminal(start)) {
            continue;
        }
        on[start] = 1;
        nodes.assign(1, start);
        edges.clear();
        extend(extend);
        on[start] = 0;
    }
}

/// a^T (x, y) - rhs at a route or point, x at columns 0..m-1, y after.
double cut_violation(const cptp::sep::Cut& cut, std::span<const double> x,
                     std::span<const double> y) {
    const auto m = static_cast<int32_t>(x.size());
    double activity = 0.0;
    for (int32_t j = 0; j < cut.size(); ++j) {
        const int32_t idx = cut.indices[j];
        activity += cut.values[j] * (idx < m ? x[idx] : y[idx - m]);
    }
    return activity - cut.rhs;
}

/// A random graph on n nodes (s = 0, t = 0 or n - 1) with R edge rows whose
/// limits bind: each is a fraction of the largest amount a route has.
cptp::Problem random_problem(std::mt19937& rng, int32_t n, bool tour, int32_t num_rows,
                             bool node_amounts, bool zero_edge_amounts) {
    std::bernoulli_distribution keep_edge(0.8);
    std::uniform_int_distribution<int> edge_amount(0, 6);
    std::uniform_int_distribution<int> node_amount(0, 4);
    std::uniform_real_distribution<double> tightness(0.3, 0.9);
    std::vector<cptp::Edge> edges;
    for (int32_t u = 0; u < n; ++u) {
        for (int32_t v = u + 1; v < n; ++v) {
            if (keep_edge(rng)) {
                edges.push_back({u, v});
            }
        }
    }
    const auto m = edges.size();
    const std::vector<double> costs(m, 1.0);
    const std::vector<double> profits(static_cast<size_t>(n), 1.0);
    const std::vector<double> demands(static_cast<size_t>(n), 0.0);
    const int32_t target = tour ? 0 : n - 1;

    cptp::Problem plain;
    plain.build(n, edges, costs, profits, demands, 1e18, 0, target);
    const auto routes = all_routes(plain);

    std::vector<cptp::EdgeResourceRow> rows;
    for (int32_t r = 0; r < num_rows; ++r) {
        cptp::EdgeResourceRow row;
        row.edge_amounts.assign(m, 0.0);
        if (!zero_edge_amounts) {
            for (auto& l : row.edge_amounts) {
                l = edge_amount(rng);
            }
        }
        row.node_amounts.assign(static_cast<size_t>(n), 0.0);
        if (node_amounts) {
            for (auto& a : row.node_amounts) {
                a = node_amount(rng);
            }
        }
        double most = 0.0;
        for (const auto& route : routes) {
            most = std::max(most, row_activity(row, route));
        }
        row.limit = std::floor(tightness(rng) * most);
        rows.push_back(std::move(row));
    }
    cptp::Problem prob;
    prob.build(n, edges, costs, profits, {demands}, {1e18}, 0, target, rows);
    return prob;
}

cptp::sep::SeparationContext context(const cptp::Problem& prob, std::span<const double> x,
                                     std::span<const double> y, double tol) {
    return cptp::sep::SeparationContext{
        .problem = prob,
        .x_values = x,
        .y_values = y,
        .x_offset = 0,
        .y_offset = prob.num_edges(),
        .tol = tol,
    };
}

}  // namespace

// Every candidate the cuts are built on, on small random graphs: every simple
// path, closed through the terminals over every edge there, for the cycle
// cover; every simple path for the path inequality. No route that fits the
// rows violates any of them, and some route that breaks a row is cut off.
TEST_CASE("Edge row cuts: no feasible tour or s-t path violates any cut", "[edge_row_cuts][sep]") {
    int64_t checked = 0;
    int64_t cover_cuts_off = 0;
    int64_t path_cuts_off = 0;
    uint32_t seed = 0;
    for (const bool tour : {true, false}) {
        for (const bool node_amounts : {false, true}) {
            for (const bool zero_edge_amounts : {false, true}) {
                if (zero_edge_amounts && !node_amounts) {
                    continue;  // no amounts at all
                }
                for (int32_t num_rows = 1; num_rows <= 2; ++num_rows) {
                    for (int32_t rep = 0; rep < 4; ++rep, ++seed) {
                        std::mt19937 rng(seed);
                        const int32_t n = 5 + static_cast<int32_t>(rng() % 3);  // 5..7
                        CAPTURE(tour, node_amounts, zero_edge_amounts, num_rows, seed, n);
                        const auto prob =
                            random_problem(rng, n, tour, num_rows, node_amounts, zero_edge_amounts);
                        const auto& g = prob.graph();
                        const auto routes = all_routes(prob);
                        std::vector<Route> feasible;
                        std::vector<Route> infeasible;
                        for (const auto& r : routes) {
                            (fits_rows(prob, r) ? feasible : infeasible).push_back(r);
                        }
                        const auto rows = cptp::sep::edge_row_cut_rows(prob);
                        REQUIRE(rows.size() == static_cast<size_t>(num_rows));
                        // y for the choice of h: random, so that h varies.
                        std::uniform_real_distribution<double> unit(0.0, 1.0);
                        std::vector<double> y_pick(static_cast<size_t>(n));

                        const auto check = [&](const cptp::sep::Cut& cut, int64_t& cuts_off) {
                            for (const auto& r : feasible) {
                                INFO("cut rhs " << cut.rhs << " size " << cut.size());
                                REQUIRE(cut_violation(cut, r.x, r.y) <= 1e-9);
                                ++checked;
                            }
                            for (const auto& r : infeasible) {
                                if (cut_violation(cut, r.x, r.y) > 0.5) {
                                    ++cuts_off;
                                    break;
                                }
                            }
                        };
                        all_paths(prob, [&](std::span<const int32_t> nodes,
                                            std::span<const int32_t> edges) {
                            for (auto& v : y_pick) {
                                v = unit(rng);
                            }
                            for (const auto& row : rows) {
                                if (const auto cut = cptp::sep::path_inequality_cut(
                                        prob, row, nodes, edges, 0, prob.num_edges())) {
                                    check(*cut, path_cuts_off);
                                }
                                for (auto head : g.incident_edges(prob.source())) {
                                    if (g.other_endpoint(head, prob.source()) != nodes.front()) {
                                        continue;
                                    }
                                    for (auto tail : g.incident_edges(prob.target())) {
                                        if (g.other_endpoint(tail, prob.target()) != nodes.back()) {
                                            continue;
                                        }
                                        if (const auto cut = cptp::sep::cycle_cover_cut(
                                                prob, row, nodes, edges, head, tail, y_pick, 0,
                                                prob.num_edges())) {
                                            check(*cut, cover_cuts_off);
                                        }
                                    }
                                }
                            }
                        });
                    }
                }
            }
        }
    }
    REQUIRE(checked > 0);
    REQUIRE(cover_cuts_off > 0);
    REQUIRE(path_cuts_off > 0);
}

// The separators, on every route that breaks a row and on mixtures of
// routes, return only cuts that every route fitting the rows satisfies, and
// cut off some of the routes that break a row.
TEST_CASE("Edge row cuts: the separators cut off no feasible tour or s-t path",
          "[edge_row_cuts][sep]") {
    int64_t cover_found = 0;
    int64_t path_found = 0;
    uint32_t seed = 1000;
    for (const bool tour : {true, false}) {
        for (const bool node_amounts : {false, true}) {
            for (int32_t rep = 0; rep < 6; ++rep, ++seed) {
                std::mt19937 rng(seed);
                const int32_t n = 5 + static_cast<int32_t>(rng() % 3);
                const int32_t num_rows = 1 + static_cast<int32_t>(rng() % 2);
                CAPTURE(tour, node_amounts, seed, n, num_rows);
                const auto prob = random_problem(rng, n, tour, num_rows, node_amounts, false);
                const auto routes = all_routes(prob);
                std::vector<Route> feasible;
                std::vector<Route> infeasible;
                for (const auto& r : routes) {
                    (fits_rows(prob, r) ? feasible : infeasible).push_back(r);
                }
                cptp::sep::CycleCoverSeparator cover(prob);
                cptp::sep::PathInequalitySeparator path(prob);

                std::vector<Route> points = infeasible;
                std::uniform_int_distribution<size_t> pick(0, routes.size() - 1);
                std::uniform_real_distribution<double> weight(0.1, 1.0);
                for (int32_t p = 0; p < 50; ++p) {
                    const auto& a = routes[pick(rng)];
                    const auto& b = routes[pick(rng)];
                    const double w = weight(rng);
                    Route mix = a;
                    for (size_t e = 0; e < mix.x.size(); ++e) {
                        mix.x[e] = (w * a.x[e]) + ((1.0 - w) * b.x[e]);
                    }
                    for (size_t i = 0; i < mix.y.size(); ++i) {
                        mix.y[i] = (w * a.y[i]) + ((1.0 - w) * b.y[i]);
                    }
                    points.push_back(std::move(mix));
                }
                for (size_t p = 0; p < points.size(); ++p) {
                    const auto& point = points[p];
                    const auto ctx = context(prob, point.x, point.y, 1e-6);
                    for (auto* sep : {static_cast<cptp::sep::Separator*>(&cover),
                                      static_cast<cptp::sep::Separator*>(&path)}) {
                        const auto cuts = sep->separate(ctx);
                        for (const auto& cut : cuts) {
                            CAPTURE(sep->name(), p);
                            REQUIRE(cut.violation > 1e-6);
                            REQUIRE_THAT(cut_violation(cut, point.x, point.y),
                                         WithinAbs(cut.violation, 1e-9));
                            for (const auto& r : feasible) {
                                REQUIRE(cut_violation(cut, r.x, r.y) <= 1e-9);
                            }
                        }
                        if (p < infeasible.size() && !cuts.empty()) {
                            ++(sep == &cover ? cover_found : path_found);
                        }
                    }
                }
            }
        }
    }
    REQUIRE(cover_found > 0);
    REQUIRE(path_found > 0);
}

namespace {

// A fractional point on depot 0 and nodes 1..4: x = 1 on 0-1, 1-2 and 2-3,
// and 1/2 on 3-0, 3-4 and 4-0, so y_4 = 1/2. Degrees hold.
const std::vector<cptp::Edge> kFracEdges = {{0, 1}, {1, 2}, {2, 3}, {0, 3}, {3, 4}, {0, 4}};
const std::vector<double> kFracX = {1.0, 1.0, 1.0, 0.5, 0.5, 0.5};
const std::vector<double> kFracY = {1.0, 1.0, 1.0, 1.0, 0.5};

cptp::Problem frac_problem(std::vector<double> edge_amounts, std::vector<double> node_amounts,
                           double limit) {
    cptp::Problem prob;
    prob.build(5, kFracEdges, std::vector<double>(6, 1.0), std::vector<double>(5, 1.0),
               {std::vector<double>(5, 0.0)}, {1e18}, 0, 0,
               {{std::move(edge_amounts), std::move(node_amounts), limit}});
    return prob;
}

bool has_cut(const std::vector<cptp::sep::Cut>& cuts, std::vector<std::pair<int32_t, double>> want,
             double rhs, double violation) {
    std::ranges::sort(want);
    for (const auto& cut : cuts) {
        std::vector<std::pair<int32_t, double>> terms;
        terms.reserve(static_cast<size_t>(cut.size()));
        for (int32_t j = 0; j < cut.size(); ++j) {
            terms.emplace_back(cut.indices[j], cut.values[j]);
        }
        std::ranges::sort(terms);
        if (terms == want && cut.rhs == rhs && std::abs(cut.violation - violation) < 1e-9) {
            return true;
        }
    }
    return false;
}

}  // namespace

// Edge 3-0 is long: the cycle 0-1-2-3-0 has 1 + 1 + 1 + 10 > 10, while the
// point has 9 <= 10. The 2-node tour 0-1-0 fits (2 <= 10), so the cut drops
// h = 2 (y = 1, first of 2 and 3) instead of the depot:
// x01 + x12 + x23 + x03 - y1 - y3 <= 1, at 3.5 - 2 = 1.5.
TEST_CASE("Edge row cuts: a cycle cover cuts off a fractional point", "[edge_row_cuts][sep]") {
    const auto prob = frac_problem({1, 1, 1, 10, 1, 1}, {0, 0, 0, 0, 0}, 10.0);
    REQUIRE(prob.satisfies_edge_rows(kFracX, kFracY));
    cptp::sep::CycleCoverSeparator sep(prob);
    const auto cuts = sep.separate(context(prob, kFracX, kFracY, 0.1));
    REQUIRE(has_cut(cuts, {{0, 1.0}, {1, 1.0}, {2, 1.0}, {3, 1.0}, {6 + 1, -1.0}, {6 + 3, -1.0}},
                    1.0, 0.5));

    // With 0-1-0 broken too (a_1 = 9: 2 + 9 > 10, and the cycle has 22),
    // the cut is eq. (10) itself: x(C) - y1 - y2 - y3 <= 0.
    const auto tight = frac_problem({1, 1, 1, 10, 1, 1}, {0, 9, 0, 0, 0}, 10.0);
    cptp::sep::CycleCoverSeparator tight_sep(tight);
    // The point breaks this row (18 > 10), which the separator does not read.
    const auto tight_cuts = tight_sep.separate(context(tight, kFracX, kFracY, 0.1));
    REQUIRE(has_cut(tight_cuts,
                    {{0, 1.0}, {1, 1.0}, {2, 1.0}, {3, 1.0}, {7, -1.0}, {8, -1.0}, {9, -1.0}}, 0.0,
                    0.5));
}

// An s-t path from 0 to 4 over edges 0-1, 1-2, 2-3, 3-4 and 2-4: the point
// x = 1 on 0-1 and 1-2, 1/2 on 2-3, 3-4 and 2-4 (y_3 = 1/2) has 8 <= 10,
// while the path 0-1-2-3-4 has 1 + 1 + 1 + 10 > 10. Its cut x01 + x12 + x23
// + x34 - y1 - y2 - y3 <= 0 is at 3 - 2.5.
TEST_CASE("Edge row cuts: a cycle cover cuts off a fractional s-t path point",
          "[edge_row_cuts][sep]") {
    const std::vector<cptp::Edge> edges = {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {2, 4}};
    cptp::Problem prob;
    prob.build(5, edges, std::vector<double>(5, 1.0), std::vector<double>(5, 1.0),
               {std::vector<double>(5, 0.0)}, {1e18}, 0, 4,
               {{{1, 1, 1, 10, 1}, {0, 0, 0, 0, 0}, 10.0}});
    const std::vector<double> x = {1.0, 1.0, 0.5, 0.5, 0.5};
    const std::vector<double> y = {1.0, 1.0, 1.0, 0.5, 1.0};
    REQUIRE(prob.satisfies_edge_rows(x, y));
    cptp::sep::CycleCoverSeparator sep(prob);
    const auto cuts = sep.separate(context(prob, x, y, 0.1));
    REQUIRE(has_cut(cuts, {{0, 1.0}, {1, 1.0}, {2, 1.0}, {3, 1.0}, {6, -1.0}, {7, -1.0}, {8, -1.0}},
                    0.0, 0.5));
}

// Node 4 is far, by edge 3-4 (l = 8) or by its own amount (a_4 = 7): a route
// running 1-2-3 and leaving 3 for 4 has at least 2 + 8 + 1 + 1 = 12 > 10, so
// W(P) = {0} for P = (1, 2, 3), and x12 + x23 - y2 - x30 <= 0 is at 2 - 1.5.
TEST_CASE("Edge row cuts: a path inequality cuts off a fractional point", "[edge_row_cuts][sep]") {
    const bool on_node = GENERATE(false, true);
    CAPTURE(on_node);
    const auto prob = on_node ? frac_problem({1, 1, 1, 1, 1, 1}, {0, 0, 0, 0, 7}, 10.0)
                              : frac_problem({1, 1, 1, 1, 8, 1}, {0, 0, 0, 0, 0}, 10.0);
    REQUIRE(prob.satisfies_edge_rows(kFracX, kFracY));
    cptp::sep::PathInequalitySeparator sep(prob);
    const auto cuts = sep.separate(context(prob, kFracX, kFracY, 0.1));
    REQUIRE(has_cut(cuts, {{1, 1.0}, {2, 1.0}, {6 + 2, -1.0}, {3, -1.0}}, 0.0, 0.5));
}

// Both separators start no path once the solve's time limit has passed
// (#268), at the points of the two tests above; a far deadline changes nothing.
TEST_CASE("Edge row cuts: the separators stop at their deadline",
          "[edge_row_cuts][sep][deadline]") {
    const auto now = std::chrono::steady_clock::now();
    const auto cover_prob = frac_problem({1, 1, 1, 10, 1, 1}, {0, 0, 0, 0, 0}, 10.0);
    const auto path_prob = frac_problem({1, 1, 1, 1, 8, 1}, {0, 0, 0, 0, 0}, 10.0);
    cptp::sep::CycleCoverSeparator cover(cover_prob);
    cptp::sep::PathInequalitySeparator path(path_prob);
    const auto check = [&](cptp::sep::Separator& sep, const cptp::Problem& prob) {
        CAPTURE(sep.name());
        auto ctx = context(prob, kFracX, kFracY, 0.1);
        const auto cuts = sep.separate(ctx);
        REQUIRE_FALSE(cuts.empty());
        ctx.deadline = now + std::chrono::hours(1);
        REQUIRE(sep.separate(ctx).size() == cuts.size());
        ctx.deadline = now - std::chrono::hours(1);
        REQUIRE(sep.separate(ctx).empty());
    };
    check(cover, cover_prob);
    check(path, path_prob);
}

// With both families on, or with the capacity cuts on the node rows (RGLM
// on too), the solve still finds the optimum: brute force on random graphs,
// tours and paths, zero and positive travel cost.
TEST_CASE("Edge row cuts: the optimum with them equals brute force", "[edge_row_cuts][model]") {
    const bool node_rows = GENERATE(false, true);
    CAPTURE(node_rows);
    const std::vector<std::pair<std::string, std::string>> cut_options =
        node_rows
            ? std::vector<std::pair<std::string, std::string>>{{"capacity_cut_edge_rows", "true"},
                                                               {"enable_rglm", "true"}}
            : std::vector<std::pair<std::string, std::string>>{{"enable_cycle_cover", "true"},
                                                               {"enable_path_ineq", "true"}};
    uint32_t seed = 2000;
    for (const bool tour : {true, false}) {
        for (const bool node_amounts : {false, true}) {
            for (const bool zero_cost : {false, true}) {
                for (int32_t rep = 0; rep < 3; ++rep, ++seed) {
                    std::mt19937 rng(seed);
                    const int32_t n = 5 + static_cast<int32_t>(rng() % 4);  // 5..8
                    CAPTURE(tour, node_amounts, zero_cost, seed, n);
                    const auto base = random_problem(rng, n, tour, 1, node_amounts, false);
                    std::uniform_int_distribution<int> cost(1, 20);
                    std::uniform_int_distribution<int> profit(1, 30);
                    std::vector<cptp::Edge> edges;
                    std::vector<double> costs;
                    const auto& g = base.graph();
                    for (auto e : g.edges()) {
                        edges.push_back({g.edge_source(e), g.edge_target(e)});
                        costs.push_back(zero_cost ? 0.0 : cost(rng));
                    }
                    std::vector<double> profits(static_cast<size_t>(n), 0.0);
                    for (int32_t i = 1; i < n; ++i) {
                        profits[i] = profit(rng);
                    }
                    const auto& row = base.edge_row(0);

                    cptp::Model model;
                    model.set_graph(n, edges, costs);
                    model.set_source(0);
                    model.set_target(base.target());
                    model.set_profits(profits);
                    model.add_capacity_resource(std::vector<double>(static_cast<size_t>(n), 0.0),
                                                1e18);
                    model.add_edge_resource(row.edge_amounts, row.limit, row.node_amounts);
                    std::vector<std::pair<std::string, std::string>> options = {
                        {"time_limit", "30"}, {"output_flag", "false"}, {"threads", "1"}};
                    options.insert(options.end(), cut_options.begin(), cut_options.end());
                    const auto result = model.solve(options);

                    // model.problem() is built by solve().
                    double want = kInf;
                    for (const auto& r : all_routes(model.problem())) {
                        if (!fits_rows(model.problem(), r)) {
                            continue;
                        }
                        double objective = 0.0;
                        for (size_t e = 0; e < r.x.size(); ++e) {
                            objective += costs[e] * r.x[e];
                        }
                        for (size_t i = 0; i < r.y.size(); ++i) {
                            objective -= profits[i] * r.y[i];
                        }
                        want = std::min(want, objective);
                    }
                    if (!std::isfinite(want)) {
                        CHECK_FALSE(result.has_solution());
                        continue;
                    }
                    REQUIRE(result.is_optimal());
                    CHECK_THAT(result.objective, WithinAbs(want, 1e-6));
                }
            }
        }
    }
}

// Node rows of the edge rows (#250). A tour 0-1-2-0 on edges 0-1 (l = 1),
// 0-2 (5), 1-2 (5): the 2-node tour 0-1-0 has 2, so the depot and node 1
// weigh 1 each (twice edge 0-1, not 1 + 5), node 2 weighs 5, and
// a = (0, 0, 1) adds 1 to it. As an s-t path 0 to 2 the terminals have one
// edge each: 1/2 and 5/2 + 1, and node 1 has (1 + 5) / 2.
TEST_CASE("Edge row node rows: weights count a tour's depot edge twice", "[edge_row_cuts][sep]") {
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    const bool tour = GENERATE(true, false);
    CAPTURE(tour);
    cptp::Problem prob;
    prob.build(3, edges, std::vector<double>(3, 1.0), std::vector<double>(3, 1.0),
               {std::vector<double>(3, 0.0)}, {1e18}, 0, tour ? 0 : 2,
               {{{1, 5, 5}, {0, 0, 1}, 2.0},
                {{1, 5, 5}, {0, 0, 0}, 1e17},
                {{0, 0, 0}, {}, 4.0},
                {{1, 5, 5}, {0, 0, 0}, 0.0}});
    const auto rows = cptp::sep::edge_node_rows(prob);
    // The unlimited row, the all-zero one and the one with L = 0 give none.
    REQUIRE(rows.size() == 1);
    const std::vector<double> want =
        tour ? std::vector<double>{1.0, 1.0, 6.0} : std::vector<double>{0.5, 3.0, 3.5};
    REQUIRE(rows[0].demand == want);
    REQUIRE_THAT(rows[0].capacity, WithinAbs(2.0, 1e-8));
    REQUIRE(rows[0].capacity >= 2.0);
}

// On small random graphs, each node row's left side is at most its edge
// row's activity on every tour (2-node tours included) and s-t path, so no
// route that fits the rows breaks a node row; and some route that breaks a
// row breaks its node row too.
TEST_CASE("Edge row node rows: no feasible tour or s-t path breaks one", "[edge_row_cuts][sep]") {
    int64_t checked = 0;
    int64_t broken = 0;
    uint32_t seed = 3000;
    for (const bool tour : {true, false}) {
        for (const bool node_amounts : {false, true}) {
            for (const bool zero_edge_amounts : {false, true}) {
                if (zero_edge_amounts && !node_amounts) {
                    continue;
                }
                for (int32_t rep = 0; rep < 6; ++rep, ++seed) {
                    std::mt19937 rng(seed);
                    const int32_t n = 4 + static_cast<int32_t>(rng() % 4);  // 4..7
                    CAPTURE(tour, node_amounts, zero_edge_amounts, seed, n);
                    const auto prob =
                        random_problem(rng, n, tour, 1, node_amounts, zero_edge_amounts);
                    const auto rows = cptp::sep::edge_node_rows(prob);
                    if (rows.empty()) {
                        continue;  // L = 0
                    }
                    REQUIRE(rows.size() == 1);
                    const auto& edge_row = prob.edge_row(0);
                    for (const auto& r : all_routes(prob)) {
                        double lhs = 0.0;
                        for (size_t i = 0; i < r.y.size(); ++i) {
                            lhs += rows[0].demand[i] * r.y[i];
                        }
                        REQUIRE(lhs <= row_activity(edge_row, r) + 1e-9);
                        if (fits_rows(prob, r)) {
                            REQUIRE(lhs <= rows[0].capacity);
                            ++checked;
                        } else if (lhs > rows[0].capacity) {
                            ++broken;
                        }
                    }
                }
            }
        }
    }
    REQUIRE(checked > 0);
    REQUIRE(broken > 0);
}

namespace {

/// The Gomory-Hu tree and support graph of a point, as the bridge builds
/// them: arcs both ways on the edges with x_e > 1e-6.
struct Support {
    cptp::digraph graph;
    std::vector<double> capacity;
    std::unique_ptr<cptp::gomory_hu_tree> tree;
};

Support support_of(const cptp::Problem& prob, std::span<const double> x) {
    const auto& g = prob.graph();
    cptp::digraph_builder builder(prob.num_nodes());
    for (auto e : g.edges()) {
        if (x[e] > 1e-6) {
            builder.add_arc(g.edge_source(e), g.edge_target(e), x[e]);
            builder.add_arc(g.edge_target(e), g.edge_source(e), x[e]);
        }
    }
    auto [graph, capacity] = builder.build();
    auto tree = std::make_unique<cptp::gomory_hu_tree>(graph, capacity, prob.source());
    return {std::move(graph), std::move(capacity), std::move(tree)};
}

}  // namespace

// RCI, multistar (both sides) and RGLM on the node rows, on every route that
// breaks a row and on mixtures of routes, under each capacity_cut_rows
// choice: every cut holds on every route that fits the rows, and each family
// cuts off some route that breaks one. The capacity rows are unbounded, so
// without the node rows there are no cuts at all.
TEST_CASE("Edge row node rows: capacity cuts on them cut off no feasible tour or s-t path",
          "[edge_row_cuts][sep]") {
    using cptp::sep::CapacityRows;
    std::vector<int64_t> found(3, 0);
    uint32_t seed = 4000;
    for (const bool tour : {true, false}) {
        for (const bool node_amounts : {false, true}) {
            for (int32_t rep = 0; rep < 6; ++rep, ++seed) {
                std::mt19937 rng(seed);
                const int32_t n = 5 + static_cast<int32_t>(rng() % 3);
                const int32_t num_rows = 1 + static_cast<int32_t>(rng() % 2);
                CAPTURE(tour, node_amounts, seed, n, num_rows);
                const auto prob = random_problem(rng, n, tour, num_rows, node_amounts, false);
                const auto routes = all_routes(prob);
                std::vector<Route> feasible;
                std::vector<Route> infeasible;
                for (const auto& r : routes) {
                    (fits_rows(prob, r) ? feasible : infeasible).push_back(r);
                }

                std::vector<Route> points = infeasible;
                std::uniform_int_distribution<size_t> pick(0, routes.size() - 1);
                std::uniform_real_distribution<double> weight(0.1, 1.0);
                for (int32_t p = 0; p < 50; ++p) {
                    const auto& a = routes[pick(rng)];
                    const auto& b = routes[pick(rng)];
                    const double w = weight(rng);
                    Route mix = a;
                    for (size_t e = 0; e < mix.x.size(); ++e) {
                        mix.x[e] = (w * a.x[e]) + ((1.0 - w) * b.x[e]);
                    }
                    for (size_t i = 0; i < mix.y.size(); ++i) {
                        mix.y[i] = (w * a.y[i]) + ((1.0 - w) * b.y[i]);
                    }
                    points.push_back(std::move(mix));
                }

                for (const auto rows :
                     {CapacityRows::kAll, CapacityRows::kMostViolated, CapacityRows::kFirst}) {
                    cptp::sep::RCISeparator rci(rows, false, true);
                    cptp::sep::MultistarSeparator multistar(rows, true, true);
                    cptp::sep::RGLMSeparator rglm(rows, false, true);
                    cptp::sep::RCISeparator rci_off(rows);
                    cptp::sep::MultistarSeparator multistar_off(rows, true);
                    cptp::sep::RGLMSeparator rglm_off(rows);
                    const std::vector<cptp::sep::Separator*> on = {&rci, &multistar, &rglm};
                    const std::vector<cptp::sep::Separator*> off = {&rci_off, &multistar_off,
                                                                    &rglm_off};
                    for (size_t p = 0; p < points.size(); ++p) {
                        const auto& point = points[p];
                        const auto support = support_of(prob, point.x);
                        auto ctx = context(prob, point.x, point.y, 1e-6);
                        ctx.flow_tree = support.tree.get();
                        ctx.support_graph = &support.graph;
                        ctx.support_capacity = &support.capacity;
                        for (size_t f = 0; f < on.size(); ++f) {
                            CAPTURE(on[f]->name(), p);
                            REQUIRE(off[f]->separate(ctx).empty());
                            const auto cuts = on[f]->separate(ctx);
                            for (const auto& cut : cuts) {
                                REQUIRE(cut.violation > 1e-6);
                                for (const auto& r : feasible) {
                                    REQUIRE(cut_violation(cut, r.x, r.y) <= 1e-9);
                                }
                            }
                            if (p < infeasible.size() && !cuts.empty()) {
                                ++found[f];
                            }
                        }
                        // Capacity row 0 is unbounded, so `first` keeps the
                        // node rows' cuts as `all` does, multistar's too.
                        if (rows == CapacityRows::kFirst) {
                            cptp::sep::MultistarSeparator all_rows(CapacityRows::kAll, true, true);
                            REQUIRE(multistar.separate(ctx).size() ==
                                    all_rows.separate(ctx).size());
                        }
                    }
                }
            }
        }
    }
    CAPTURE(found);
    REQUIRE(found[0] > 0);
    REQUIRE(found[1] > 0);
    REQUIRE(found[2] > 0);
}
