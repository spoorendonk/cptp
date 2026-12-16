// The primal heuristics keep the edge resource rows (#244).

#include "core/problem.h"
#include "heuristic/primal_heuristic.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

namespace h = cptp::heuristic;

constexpr double kInf = std::numeric_limits<double>::infinity();

/// A random instance on n nodes: about three quarters of the edges, source 0
/// and target 0 (a tour) or n - 1 (a path), capacity 70% of the total demand.
struct RandomInstance {
    int32_t n = 0;
    int32_t target = 0;
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    std::vector<double> profits;
    std::vector<double> demands;
    double capacity = 0.0;
};

RandomInstance random_instance(std::mt19937& rng, bool tour, bool zero_cost) {
    RandomInstance inst;
    inst.n = 6 + static_cast<int32_t>(rng() % 15);  // 6..20
    inst.target = tour ? 0 : inst.n - 1;
    std::uniform_int_distribution<int> cost(1, 20);
    std::uniform_int_distribution<int> profit(1, 30);
    std::uniform_int_distribution<int> demand(0, 5);
    std::bernoulli_distribution keep_edge(0.75);
    for (int32_t u = 0; u < inst.n; ++u) {
        for (int32_t v = u + 1; v < inst.n; ++v) {
            if (keep_edge(rng)) {
                inst.edges.push_back({u, v});
                inst.costs.push_back(zero_cost ? 0.0 : cost(rng));
            }
        }
    }
    inst.profits.assign(static_cast<size_t>(inst.n), 0.0);
    inst.demands.assign(static_cast<size_t>(inst.n), 0.0);
    double total = 0.0;
    for (int32_t i = 1; i < inst.n; ++i) {
        inst.profits[i] = profit(rng);
        inst.demands[i] = demand(rng);
        total += inst.demands[i];
    }
    inst.capacity = std::floor(0.7 * total);
    return inst;
}

cptp::Problem build(const RandomInstance& inst, std::vector<cptp::EdgeResourceRow> rows = {}) {
    cptp::Problem prob;
    prob.build(inst.n, inst.edges, inst.costs, inst.profits, {inst.demands}, {inst.capacity}, 0,
               inst.target, std::move(rows));
    return prob;
}

/// Row r's load at a solution's columns, x then y.
double load(const cptp::EdgeResourceRow& row, std::span<const double> cols) {
    const size_t m = row.edge_amounts.size();
    double total = 0.0;
    for (size_t e = 0; e < m; ++e) {
        total += row.edge_amounts[e] * cols[e];
    }
    for (size_t i = 0; i < row.node_amounts.size(); ++i) {
        total += row.node_amounts[i] * cols[m + i];
    }
    return total;
}

/// Whether a solution's columns satisfy every capacity and edge row.
bool keeps_rows(const cptp::Problem& prob, std::span<const double> cols) {
    const auto m = static_cast<size_t>(prob.num_edges());
    const auto n = static_cast<size_t>(prob.num_nodes());
    REQUIRE(cols.size() == m + n);
    for (int32_t k = 0; k < prob.num_capacities(); ++k) {
        double used = 0.0;
        for (size_t i = 0; i < n; ++i) {
            used += prob.demand(k, static_cast<int32_t>(i)) * cols[m + i];
        }
        if (used > prob.capacity(k) + 1e-9) {
            return false;
        }
    }
    return prob.satisfies_edge_rows(cols.subspan(0, m), cols.subspan(m, n), 1e-9);
}

h::HeuristicResult warm_start(const cptp::Problem& prob) {
    return h::build_initial_solution(prob, 12, 0.0, {}, {}, 0.0, kInf, 1);
}

/// LP values in [0, 1] for the LP-guided heuristic, a quarter of them above
/// its thresholds.
std::pair<std::vector<double>, std::vector<double>> random_lp(std::mt19937& rng,
                                                              const cptp::Problem& prob) {
    std::uniform_real_distribution<double> value(0.0, 1.0);
    std::vector<double> x(static_cast<size_t>(prob.num_edges()));
    std::vector<double> y(static_cast<size_t>(prob.num_nodes()));
    for (auto& v : x) {
        v = value(rng) < 0.25 ? value(rng) : 0.0;
    }
    for (auto& v : y) {
        v = value(rng);
    }
    return {std::move(x), std::move(y)};
}

}  // namespace

// Every tour or s-t path the warm start, a construction restart and the
// LP-guided heuristic return satisfies every row. The limits are a fraction
// of what the heuristics' tour without edge rows uses, so they bind it.
TEST_CASE("Heuristics: their tours and paths keep every edge row", "[heuristic][edge_rows]") {
    int32_t cases = 0;
    int32_t binding = 0;
    int32_t found = 0;
    for (const bool tour : {true, false}) {
        for (int32_t num_rows = 1; num_rows <= 3; ++num_rows) {
            for (const bool node_amounts : {false, true}) {
                for (const bool zero_cost : {false, true}) {
                    for (uint32_t seed = 0; seed < 6; ++seed) {
                        std::mt19937 rng(seed + (100U * static_cast<uint32_t>(cases)));
                        ++cases;
                        const auto inst = random_instance(rng, tour, zero_cost);
                        CAPTURE(tour, num_rows, node_amounts, zero_cost, seed, inst.n);

                        const auto plain = warm_start(build(inst));
                        std::uniform_int_distribution<int> edge_amount(0, 10);
                        std::uniform_int_distribution<int> node_amount(0, 6);
                        std::uniform_real_distribution<double> tightness(0.4, 1.0);
                        std::vector<cptp::EdgeResourceRow> rows;
                        for (int32_t r = 0; r < num_rows; ++r) {
                            cptp::EdgeResourceRow row;
                            for (size_t e = 0; e < inst.edges.size(); ++e) {
                                row.edge_amounts.push_back(edge_amount(rng));
                            }
                            row.node_amounts.assign(static_cast<size_t>(inst.n), 0.0);
                            if (node_amounts) {
                                for (auto& a : row.node_amounts) {
                                    a = node_amount(rng);
                                }
                            }
                            const double used =
                                plain.col_values.empty() ? 20.0 : load(row, plain.col_values);
                            row.limit = std::floor(tightness(rng) * used);
                            rows.push_back(std::move(row));
                        }
                        const auto prob = build(inst, rows);
                        if (!plain.col_values.empty() && !keeps_rows(prob, plain.col_values)) {
                            ++binding;
                        }

                        const auto ws = warm_start(prob);
                        if (!ws.col_values.empty()) {
                            ++found;
                            CHECK(keeps_rows(prob, ws.col_values));
                            CHECK(std::isfinite(ws.objective));
                        }

                        std::vector<int32_t> customers;
                        for (int32_t i = 1; i < inst.n; ++i) {
                            if (i != inst.target) {
                                customers.push_back(i);
                            }
                        }
                        auto order = customers;
                        std::ranges::shuffle(order, rng);
                        const auto [route, obj] = h::detail::single_restart(prob, customers, order);
                        // A path start [s, t] with no edge, left to the ILS
                        // kicks to repair as before #244, is the one route
                        // without an edge; the last pick skips it.
                        if (!h::detail::seed_uses_active_edges(prob, route)) {
                            CHECK(route.size() == 2);
                            CHECK_FALSE(h::detail::route_keeps_rows(prob, route));
                        } else if (std::isfinite(obj)) {
                            CHECK(keeps_rows(prob, h::detail::tour_to_solution(prob, route)));
                        }

                        const auto [x_lp, y_lp] = random_lp(rng, prob);
                        for (const bool with_incumbent : {false, true}) {
                            const std::span<const double> incumbent =
                                with_incumbent ? std::span<const double>(ws.col_values)
                                               : std::span<const double>();
                            const auto lpg =
                                h::lp_guided_heuristic(prob, x_lp, y_lp, incumbent, 0.0, 0, 8, seed,
                                                       0.1, 0.5, 0.1, 0.3, 1);
                            if (!lpg.col_values.empty()) {
                                CHECK(keeps_rows(prob, lpg.col_values));
                            }
                        }
                    }
                }
            }
        }
    }
    // The rows broke the tour found without them in most cases, and the
    // heuristics still found a tour in most: the test tests the rows.
    CHECK(binding * 2 > cases);
    CHECK(found * 2 > cases);
}

// At zero travel cost every reordering is a tie in the objective. Depot 0 and
// customers 1..4, all with profit 10, one battery row with limit 10. The
// start 0-1-3-2-0 uses all of it (1 + 4 + 4 + 1); 0-3-1-2-0, the same
// customers, uses 7. Customer 4 costs at least 2 more anywhere (3 + 3 - 4),
// so it fits into the shorter tour but not the start: the local search has to
// take the reordering for the room it frees to collect it.
TEST_CASE("Heuristics: at zero travel cost, LS reorders to fit one more",
          "[heuristic][edge_rows]") {
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 2},
                                           {1, 3}, {1, 4}, {2, 3}, {2, 4}, {3, 4}};
    const std::vector<double> battery = {1, 1, 1, 3, 1, 4, 3, 4, 3, 3};
    cptp::Problem prob;
    prob.build(5, edges, std::vector<double>(edges.size(), 0.0), {0, 10, 10, 10, 10},
               {{0, 0, 0, 0, 0}}, {100.0}, 0, 0, {{battery, {}, 10.0}});

    std::vector<int32_t> tour = {0, 1, 3, 2, 0};
    std::vector<bool> in_tour;
    h::detail::Residual remaining_cap;
    REQUIRE(h::detail::init_seed_state(prob, tour, in_tour, remaining_cap));

    // The setup: customer 4 fits at no position of the start.
    h::detail::EdgeRowSlack slack(prob, tour);
    REQUIRE(slack.active());
    for (size_t pos = 1; pos < tour.size(); ++pos) {
        slack.begin_move();
        slack.stage_edge(tour[pos - 1], tour[pos], -1.0);
        slack.stage_edge(tour[pos - 1], 4, 1.0);
        slack.stage_edge(4, tour[pos], 1.0);
        REQUIRE_FALSE(slack.move_fits(1e-9));
    }

    h::detail::local_search(prob, tour, in_tour, remaining_cap, {}, 50);
    INFO("tour size " << tour.size());
    REQUIRE(tour.size() == 6);  // the depot twice and all four customers
    REQUIRE(h::detail::tour_objective(prob, tour) == -40.0);
    const auto cols = h::detail::tour_to_solution(prob, tour);
    REQUIRE(keeps_rows(prob, cols));
    REQUIRE(load(prob.edge_row(0), cols) == 9.0);
}

// A drop that leaves the objective as it is, taken for the room it frees, is
// not undone by an add of the same customer at no gain: the two would
// alternate until the iteration limit. On the triangle 0-1-2 with unit costs,
// customer 2's profit 1 equals its detour, and the row (one per edge, limit
// 10) has room either way.
TEST_CASE("Heuristics: LS does not undo a drop taken for room", "[heuristic][edge_rows]") {
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    cptp::Problem prob;
    prob.build(3, edges, {1.0, 1.0, 1.0}, {0, 10, 1}, {{0, 0, 0}}, {100.0}, 0, 0,
               {{{1.0, 1.0, 1.0}, {}, 10.0}});

    std::vector<int32_t> tour = {0, 1, 2, 0};
    std::vector<bool> in_tour;
    h::detail::Residual remaining_cap;
    REQUIRE(h::detail::init_seed_state(prob, tour, in_tour, remaining_cap));
    REQUIRE(h::detail::tour_objective(prob, tour) == -8.0);

    constexpr int kMaxIter = 1000;
    const int iterations =
        h::detail::local_search(prob, tour, in_tour, remaining_cap, {}, kMaxIter);
    INFO("iterations " << iterations);
    REQUIRE(iterations < 10);
    REQUIRE(tour == std::vector<int32_t>{0, 1, 0});  // the drop, for one edge of room
    REQUIRE(h::detail::tour_objective(prob, tour) == -8.0);
}

// The last check before a route goes out sums its loads afresh: a route that
// breaks a row, or a path start with no edge, is skipped, and the validator
// throws on the row as it does on a capacity.
TEST_CASE("Heuristics: a route breaking a row or missing an edge is no solution",
          "[heuristic][edge_rows]") {
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    cptp::Problem tour_prob;
    tour_prob.build(3, edges, {1.0, 1.0, 1.0}, {0, 10, 10}, {{0, 0, 0}}, {100.0}, 0, 0,
                    {{{1.0, 1.0, 1.0}, {}, 2.0}});
    const std::vector<int32_t> both = {0, 1, 2, 0};  // three edges
    const std::vector<int32_t> one = {0, 1, 0};      // the depot edge twice
    CHECK_FALSE(h::detail::route_keeps_rows(tour_prob, both));
    CHECK_THROWS_AS(h::detail::validate_tour_or_throw(tour_prob, both), std::runtime_error);
    CHECK(h::detail::route_keeps_rows(tour_prob, one));
    CHECK_NOTHROW(h::detail::validate_tour_or_throw(tour_prob, one));

    const std::vector<cptp::Edge> chain = {{0, 1}, {1, 2}};  // no edge 0-2
    cptp::Problem path_prob;
    path_prob.build(3, chain, {1.0, 1.0}, {0, 10, 0}, {{0, 0, 0}}, {100.0}, 0, 2);
    CHECK_FALSE(h::detail::route_keeps_rows(path_prob, std::vector<int32_t>{0, 2}));
    CHECK(h::detail::route_keeps_rows(path_prob, std::vector<int32_t>{0, 1, 2}));
}

// The path 0-1-2 has no edge 0-2, and customer 1 breaks the row: the only
// route left is the start [0, 2], which every restart returns. The last pick
// of the LP-guided heuristic and of the warm start skips it, no throw.
TEST_CASE("Heuristics: skip the start of a path with no edge, no throw", "[heuristic][edge_rows]") {
    const std::vector<cptp::Edge> chain = {{0, 1}, {1, 2}};
    cptp::Problem prob;
    prob.build(3, chain, {1.0, 1.0}, {0, 10, 0}, {{0, 0, 0}}, {100.0}, 0, 2,
               {{{0.0, 0.0}, {0.0, 5.0, 0.0}, 1.0}});
    const std::vector<double> x_lp = {1.0, 1.0};
    const std::vector<double> y_lp = {1.0, 1.0, 1.0};
    h::HeuristicResult lpg;
    REQUIRE_NOTHROW(
        lpg = h::lp_guided_heuristic(prob, x_lp, y_lp, {}, 0.0, 0, 8, 0, 0.1, 0.5, 0.1, 0.3, 1));
    CHECK(lpg.col_values.empty());
    h::HeuristicResult ws;
    REQUIRE_NOTHROW(ws = warm_start(prob));
    CHECK(ws.col_values.empty());
}

// A row without a limit, or without a positive amount, is no row for the
// heuristics: their tours are the ones without it.
TEST_CASE("Heuristics: an unlimited or empty edge row changes no tour", "[heuristic][edge_rows]") {
    for (const bool tour : {true, false}) {
        for (uint32_t seed = 0; seed < 8; ++seed) {
            std::mt19937 rng(seed);
            const auto inst = random_instance(rng, tour, seed % 2 == 1);
            CAPTURE(tour, seed, inst.n);
            const auto plain = build(inst);
            const auto [x_lp, y_lp] = random_lp(rng, plain);
            const auto m = inst.edges.size();
            const auto n = static_cast<size_t>(inst.n);
            for (const auto& row : {cptp::EdgeResourceRow{std::vector<double>(m, 1.0),
                                                          std::vector<double>(n, 1.0), 1e18},
                                    cptp::EdgeResourceRow{std::vector<double>(m, 0.0), {}, 0.0}}) {
                const auto prob = build(inst, {row});
                const auto want = warm_start(plain);
                const auto got = warm_start(prob);
                CHECK(got.col_values == want.col_values);
                CHECK(got.objective == want.objective);
                const auto want_lpg = h::lp_guided_heuristic(plain, x_lp, y_lp, {}, 0.0, 0, 8, seed,
                                                             0.1, 0.5, 0.1, 0.3, 1);
                const auto got_lpg = h::lp_guided_heuristic(prob, x_lp, y_lp, {}, 0.0, 0, 8, seed,
                                                            0.1, 0.5, 0.1, 0.3, 1);
                CHECK(got_lpg.col_values == want_lpg.col_values);
                CHECK(got_lpg.objective == want_lpg.objective);
            }
        }
    }
}
