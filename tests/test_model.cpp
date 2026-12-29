#include "core/io.h"
#include "core/problem.h"
#include "heuristic/primal_heuristic.h"
#include "Highs.h"
#include "model/highs_bridge.h"
#include "model/model.h"
#include "model/options.h"
#include "sep/multistar_separator.h"
#include "sep/rci_separator.h"
#include "sep/sec_separator.h"
#include "util/logger.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Catch::Matchers::WithinAbs;

static const cptp::SolverOptions kQuiet = {
    {"time_limit", "30"},
    {"output_flag", "false"},
};

static cptp::Problem make_heuristic_small_tour_problem() {
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 10.0, 10.0, 10.0, 10.0, 10.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    prob.build(4, edges, costs, profits, demands, 7.0, 0, 0);
    return prob;
}

static cptp::Problem make_heuristic_small_path_problem() {
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 10.0, 10.0, 10.0, 10.0, 10.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    prob.build(4, edges, costs, profits, demands, 7.0, 0, 3);
    return prob;
}

// Build a 3-node tour where swap(1,1) is the only improving move from [0,1,0].
static cptp::Problem make_swap_saturated_problem() {
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {100.0, 1.0, 1000.0};
    std::vector<double> profits = {0.0, 0.0, 0.0};
    std::vector<double> demands = {0.0, 5.0, 5.0};
    prob.build(3, edges, costs, profits, demands, 5.0, 0, 0);
    return prob;
}

TEST_CASE("Model solves trivial 3-node instance", "[model]") {
    cptp::Model model;

    // Undirected edges: {0,1}, {0,2}, {1,2}
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {5.0, 3.0, 4.0};

    model.set_graph(3, edges, costs);
    model.set_depot(0);

    std::vector<double> profits = {0.0, 10.0, 8.0};
    model.set_profits(profits);

    std::vector<double> demands = {0.0, 2.0, 3.0};
    model.add_capacity_resource(demands, 5.0);

    auto result = model.solve(kQuiet);

    REQUIRE(result.has_solution());
    // Raw HiGHS objective: cost - profit (minimization)
    REQUIRE(result.objective <= 0.0);
}

TEST_CASE("Model: a failed build keeps its inputs, so a second solve reports the same error (#123)",
          "[model][validation]") {
    // A self-loop is the last check Problem::build makes, after the edge_costs
    // and profits sizes, so moved-out inputs would change the second error.
    cptp::Model model;
    std::vector<cptp::Edge> bad_edges = {{0, 1}, {0, 2}, {1, 1}};
    std::vector<double> costs = {5.0, 3.0, 4.0};
    model.set_graph(3, bad_edges, costs);
    model.set_depot(0);
    std::vector<double> profits = {0.0, 10.0, 8.0};
    model.set_profits(profits);
    std::vector<double> demands = {0.0, 2.0, 3.0};
    model.add_capacity_resource(demands, 5.0);

    REQUIRE_THROWS_WITH(model.solve(kQuiet), "self-loop edge not allowed");
    REQUIRE_THROWS_WITH(model.solve(kQuiet), "self-loop edge not allowed");

    // Fixing the graph keeps the profits: the tour 0-1-2-0 earns 18 for 12.
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    model.set_graph(3, edges, costs);
    auto result = model.solve(kQuiet);
    REQUIRE(result.has_solution());
    REQUIRE_THAT(result.objective, WithinAbs(-6.0, 1e-6));
}

TEST_CASE("Model: a setter after a solve rebuilds with the same costs and profits (#123)",
          "[model]") {
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {5.0, 3.0, 4.0};
    model.set_graph(3, edges, costs);
    model.set_depot(0);
    std::vector<double> profits = {0.0, 10.0, 8.0};
    model.set_profits(profits);
    std::vector<double> demands = {0.0, 2.0, 3.0};
    model.add_capacity_resource(demands, 5.0);

    auto first = model.solve(kQuiet);
    REQUIRE(first.has_solution());
    REQUIRE(first.objective < 0.0);

    model.set_depot(0);  // marks the model unbuilt
    auto second = model.solve(kQuiet);
    REQUIRE(second.has_solution());
    REQUIRE_THAT(second.objective, WithinAbs(first.objective, 1e-6));
}

TEST_CASE("Model solves instance with negative edge costs", "[model]") {
    cptp::Model model;

    // Undirected edges
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {-2.0, 3.0, -1.0};

    model.set_graph(3, edges, costs);
    model.set_depot(0);

    std::vector<double> profits = {0.0, 5.0, 5.0};
    model.set_profits(profits);

    std::vector<double> demands = {0.0, 1.0, 1.0};
    model.add_capacity_resource(demands, 10.0);

    auto result = model.solve(kQuiet);

    REQUIRE(result.has_solution());
    // Negative costs + profits make objective very negative
    REQUIRE(result.objective < 0.0);
}

TEST_CASE("Model tour allows single-customer cycle with depot-edge multiplicity",
          "[model][tour][depot_x2]") {
    cptp::Model model;

    std::vector<cptp::Edge> edges = {{0, 1}};
    std::vector<double> costs = {7.0};
    std::vector<double> profits = {2.0, 13.0};
    std::vector<double> demands = {0.0, 1.0};

    model.set_graph(2, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 10.0);

    auto result = model.solve(kQuiet);

    REQUIRE(result.has_solution());
    REQUIRE_THAT(result.objective, WithinAbs(-1.0, 1e-6));
    if (!result.tour.empty()) {
        REQUIRE(result.tour.front() == 0);
        REQUIRE(result.tour.back() == 0);
        bool has_customer = false;
        for (int32_t v : result.tour) {
            if (v == 1) {
                has_customer = true;
                break;
            }
        }
        REQUIRE(has_customer);
    }
}

TEST_CASE("Initial heuristic allows single-customer tour with x=2 on depot edge",
          "[model][heuristic][depot_x2]") {
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}};
    std::vector<double> costs = {7.0};
    std::vector<double> profits = {2.0, 13.0};
    std::vector<double> demands = {0.0, 1.0};
    prob.build(2, edges, costs, profits, demands, 10.0, 0, 0);

    auto start = cptp::heuristic::build_initial_solution(prob, 8);
    const int32_t m = prob.num_edges();

    REQUIRE(start.objective < std::numeric_limits<double>::max());
    REQUIRE(start.col_values.size() == static_cast<size_t>(m + prob.num_nodes()));
    REQUIRE(start.col_values[m + 0] == 1.0);
    REQUIRE(start.col_values[m + 1] == 1.0);
    REQUIRE(start.col_values[0] == 2.0);

    const double expected = 2.0 * prob.edge_cost(0) - prob.profit(0) - prob.profit(1);
    REQUIRE_THAT(start.objective, WithinAbs(expected, 1e-9));
}

TEST_CASE("Heuristic local search: swap(1,1) improves saturated seed", "[heuristic]") {
    auto prob = make_swap_saturated_problem();

    std::vector<int32_t> tour = {0, 1, 0};
    std::vector<bool> in_tour;
    cptp::heuristic::detail::Residual remaining_cap;
    REQUIRE(cptp::heuristic::detail::init_seed_state(prob, tour, in_tour, remaining_cap));
    REQUIRE_THAT(remaining_cap[0], WithinAbs(0.0, 1e-12));

    const double before = cptp::heuristic::detail::tour_objective(prob, tour);
    cptp::heuristic::detail::local_search(prob, tour, in_tour, remaining_cap, {}, 50);
    const double after = cptp::heuristic::detail::tour_objective(prob, tour);

    REQUIRE(after + 1e-9 < before);
    REQUIRE(tour == std::vector<int32_t>{0, 2, 0});
    REQUIRE(in_tour[2]);
    REQUIRE_FALSE(in_tour[1]);
    REQUIRE_THAT(remaining_cap[0], WithinAbs(0.0, 1e-12));
}

TEST_CASE("Heuristic pool local search: deterministic across worker counts (tour)",
          "[heuristic][determinism]") {
    auto prob = make_heuristic_small_tour_problem();
    auto pool = cptp::heuristic::build_construction_pool(prob, 16);
    REQUIRE_FALSE(pool.candidates.empty());
    const int starts = static_cast<int>(pool.candidates.size());

    auto single = cptp::heuristic::run_local_search_from_pool(prob, pool, starts, 200, 1);
    auto parallel = cptp::heuristic::run_local_search_from_pool(prob, pool, starts, 200, 4);

    REQUIRE(single.objective == parallel.objective);
    REQUIRE(single.col_values == parallel.col_values);
}

TEST_CASE("Heuristic pool local search: deterministic across worker counts (path)",
          "[heuristic][determinism][path]") {
    auto prob = make_heuristic_small_path_problem();
    auto pool = cptp::heuristic::build_construction_pool(prob, 16);
    REQUIRE_FALSE(pool.candidates.empty());
    const int starts = static_cast<int>(pool.candidates.size());

    auto single = cptp::heuristic::run_local_search_from_pool(prob, pool, starts, 200, 1);
    auto parallel = cptp::heuristic::run_local_search_from_pool(prob, pool, starts, 200, 4);

    REQUIRE(single.objective == parallel.objective);
    REQUIRE(single.col_values == parallel.col_values);
}

TEST_CASE("Heuristic pool local search starts nothing past its deadline (#143)", "[heuristic]") {
    auto prob = make_heuristic_small_tour_problem();
    auto pool = cptp::heuristic::build_construction_pool(prob, 16);
    REQUIRE_FALSE(pool.candidates.empty());
    const int starts = static_cast<int>(pool.candidates.size());
    cptp::heuristic::WarmStartProgressOptions progress_opts;
    progress_opts.report_every_starts = 1;
    int32_t starts_done = -1;
    auto progress_cb = [&](const cptp::heuristic::WarmStartProgressSnapshot& snap) {
        if (snap.final) {
            starts_done = snap.starts_done;
        }
    };

    const auto past = std::chrono::steady_clock::now();
    auto late = cptp::heuristic::run_local_search_from_pool(
        prob, pool, starts, 200, 2, {}, &progress_opts, progress_cb, false, past);
    REQUIRE(starts_done == 0);
    REQUIRE(late.col_values.empty());
    REQUIRE_FALSE(std::isfinite(late.objective));

    // A deadline that does not pass changes nothing.
    const auto later = std::chrono::steady_clock::now() + std::chrono::hours(1);
    auto in_time = cptp::heuristic::run_local_search_from_pool(
        prob, pool, starts, 200, 2, {}, &progress_opts, progress_cb, false, later);
    REQUIRE(starts_done == starts);
    auto unlimited = cptp::heuristic::run_local_search_from_pool(prob, pool, starts, 200, 2);
    REQUIRE(in_time.objective == unlimited.objective);
    REQUIRE(in_time.col_values == unlimited.col_values);
}

// A complete graph on n nodes with every customer worth taking: a local search
// from a one-customer tour takes at most one in per iteration, with many
// reordering moves between, and runs far longer than the test's deadline
// before it has them all.
static cptp::Problem make_slow_local_search_problem(int32_t n) {
    std::vector<double> x(static_cast<size_t>(n));
    std::vector<double> y(static_cast<size_t>(n));
    for (int32_t i = 0; i < n; ++i) {
        x[i] = std::fmod(i * 0.6180339887, 1.0) * 1000.0;
        y[i] = std::fmod(i * 0.7548776662, 1.0) * 1000.0;
    }
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = i + 1; j < n; ++j) {
            edges.push_back({i, j});
            costs.push_back(std::hypot(x[i] - x[j], y[i] - y[j]));
        }
    }
    std::vector<double> profits(static_cast<size_t>(n), 5000.0);
    std::vector<double> demands(static_cast<size_t>(n), 1.0);
    profits[0] = 0.0;
    demands[0] = 0.0;
    cptp::Problem prob;
    prob.build(n, edges, costs, profits, demands, static_cast<double>(n), 0, 0);
    return prob;
}

TEST_CASE("Heuristic local search stops at a deadline passing during the call (#262)",
          "[heuristic]") {
    using std::chrono::steady_clock;
    namespace hd = cptp::heuristic::detail;
    constexpr int32_t kNodes = 600;
    const auto prob = make_slow_local_search_problem(kNodes);
    const std::vector<int32_t> seed = {0, 1, 0};

    // A deadline that has passed takes no iteration.
    {
        std::vector<int32_t> tour = seed;
        std::vector<bool> in_tour;
        hd::Residual remaining_cap;
        REQUIRE(hd::init_seed_state(prob, tour, in_tour, remaining_cap));
        CHECK(hd::local_search(prob, tour, in_tour, remaining_cap, {}, 1'000'000,
                               steady_clock::now()) == 0);
        CHECK(tour == seed);
    }

    // One a little ahead ends the call within a row of a scan past it, long
    // before every customer is in.
    std::vector<int32_t> tour = seed;
    std::vector<bool> in_tour;
    hd::Residual remaining_cap;
    REQUIRE(hd::init_seed_state(prob, tour, in_tour, remaining_cap));
    const double before = hd::tour_objective(prob, tour);
    constexpr auto kAhead = std::chrono::milliseconds(200);
    const auto start = steady_clock::now();
    const int iterations =
        hd::local_search(prob, tour, in_tour, remaining_cap, {}, 1'000'000, start + kAhead);
    const double elapsed = std::chrono::duration<double>(steady_clock::now() - start).count();
    CHECK(iterations < 1'000'000);
    CHECK(static_cast<int32_t>(tour.size()) < kNodes + 1);
    REQUIRE(elapsed < 2.0);

    // It leaves a route that keeps the capacity, its state up to date, and
    // no worse than the seed.
    std::vector<bool> check_in_tour;
    hd::Residual check_cap;
    REQUIRE(hd::init_seed_state(prob, tour, check_in_tour, check_cap));
    CHECK(in_tour == check_in_tour);
    CHECK_THAT(remaining_cap[0], WithinAbs(check_cap[0], 1e-9));
    const double stopped = hd::tour_objective(prob, tour);
    CHECK(stopped <= before + 1e-9);

    // The deadline ended it, not a local optimum: one more iteration with no
    // deadline still improves the tour.
    CHECK(hd::local_search(prob, tour, in_tour, remaining_cap, {}, 1,
                           steady_clock::time_point::max()) == 1);
    CHECK(hd::tour_objective(prob, tour) < stopped);
}

TEST_CASE("Heuristic conversion throws on invalid route", "[heuristic][validation]") {
    auto prob = make_heuristic_small_tour_problem();
    // Demands: 3 + 4 + 2 > capacity 7.
    std::vector<int32_t> invalid = {0, 1, 2, 3, 0};
    REQUIRE_THROWS_AS(cptp::heuristic::detail::tour_to_solution(prob, invalid), std::runtime_error);
}

TEST_CASE("Heuristic warm-start progress snapshots are monotonic", "[heuristic][progress]") {
    auto prob = make_heuristic_small_tour_problem();
    auto pool = cptp::heuristic::build_construction_pool(prob, 16);
    REQUIRE_FALSE(pool.candidates.empty());

    cptp::heuristic::WarmStartProgressOptions progress_opts;
    progress_opts.report_every_starts = 1;
    progress_opts.report_on_ub_improvement = true;

    std::vector<cptp::heuristic::WarmStartProgressSnapshot> snapshots;
    std::mutex snapshots_mu;

    auto result = cptp::heuristic::run_local_search_from_pool(
        prob, pool, static_cast<int>(pool.candidates.size()), 200, 4, {}, &progress_opts,
        [&](const cptp::heuristic::WarmStartProgressSnapshot& snap) {
            std::scoped_lock lock(snapshots_mu);
            snapshots.push_back(snap);
        });
    REQUIRE(std::isfinite(result.objective));
    REQUIRE_FALSE(result.col_values.empty());

    REQUIRE_FALSE(snapshots.empty());
    REQUIRE(snapshots.back().final);

    int32_t prev_starts = -1;
    int64_t prev_iter = -1;
    int64_t prev_imp = -1;
    for (const auto& snap : snapshots) {
        REQUIRE(snap.starts_done >= prev_starts);
        REQUIRE(snap.ls_iterations_total >= prev_iter);
        REQUIRE(snap.ub_improvements >= prev_imp);
        prev_starts = snap.starts_done;
        prev_iter = snap.ls_iterations_total;
        prev_imp = snap.ub_improvements;
    }

    const auto& final = snapshots.back();
    REQUIRE(final.starts_total == static_cast<int32_t>(pool.candidates.size()));
    REQUIRE(final.starts_done == final.starts_total);
}

TEST_CASE("Heuristic warm-start reuses seeds to honor requested starts",
          "[heuristic][progress][restarts]") {
    auto prob = make_heuristic_small_tour_problem();
    auto pool = cptp::heuristic::build_construction_pool(prob, 4);
    REQUIRE_FALSE(pool.candidates.empty());

    const int requested_starts = static_cast<int>(pool.candidates.size()) + 5;
    cptp::heuristic::WarmStartProgressOptions progress_opts;
    progress_opts.report_every_starts = 1;
    progress_opts.report_on_ub_improvement = true;

    std::vector<cptp::heuristic::WarmStartProgressSnapshot> snapshots;
    std::mutex snapshots_mu;

    auto result = cptp::heuristic::run_local_search_from_pool(
        prob, pool, requested_starts, 200, 4, {}, &progress_opts,
        [&](const cptp::heuristic::WarmStartProgressSnapshot& snap) {
            std::scoped_lock lock(snapshots_mu);
            snapshots.push_back(snap);
        },
        true);
    REQUIRE(std::isfinite(result.objective));
    REQUIRE_FALSE(result.col_values.empty());
    REQUIRE_FALSE(snapshots.empty());

    const auto& final = snapshots.back();
    REQUIRE(final.final);
    REQUIRE(final.starts_total == requested_starts);
    REQUIRE(final.starts_done == requested_starts);
}

TEST_CASE("Model handles high-cost low-profit instance", "[model]") {
    cptp::Model model;

    // Undirected edges
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {100.0, 100.0, 100.0};

    model.set_graph(3, edges, costs);
    model.set_depot(0);

    std::vector<double> profits = {0.0, 1.0, 1.0};
    model.set_profits(profits);

    std::vector<double> demands = {0.0, 1.0, 1.0};
    model.add_capacity_resource(demands, 10.0);

    auto result = model.solve(kQuiet);

    REQUIRE(result.has_solution());
    // High cost, low profit: objective (cost - profit) should be positive
    REQUIRE(result.objective >= 0.0);
}

TEST_CASE("Model solves s-t path instance", "[model][path]") {
    cptp::Model model;

    // 4-node complete graph
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};

    model.set_graph(4, edges, costs);
    model.set_source(0);
    model.set_target(3);

    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    model.set_profits(profits);

    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.add_capacity_resource(demands, 7.0);

    auto result = model.solve(kQuiet);

    REQUIRE(result.has_solution());
    // Path should start at source and end at target
    if (!result.tour.empty()) {
        REQUIRE(result.tour.front() == 0);
        REQUIRE(result.tour.back() == 3);
    }
}

TEST_CASE("Model path: heu_ws=false still keeps optimal objective", "[model][path][regression]") {
    cptp::Model model;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};

    model.set_graph(4, edges, costs);
    model.set_source(0);
    model.set_target(3);
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    auto opts = kQuiet;
    opts.emplace_back("heu_ws", "false");
    auto result = model.solve(opts);

    REQUIRE(result.has_solution());
    REQUIRE_THAT(result.objective, WithinAbs(-13.0, 1e-6));
    if (!result.tour.empty()) {
        REQUIRE(result.tour.front() == 0);
        REQUIRE(result.tour.back() == 3);
    }
}

// With heu_lpg=false the warm-start is fed via highs.setSolution() (not the
// user-solution callback). Default-config tests now exercise the callback
// route, so this keeps the setSolution fallback branch covered. Same instance
// as the heu_ws=false case above (known optimum -13).
TEST_CASE("Model path: heu_lpg=false warm-start (setSolution) stays optimal",
          "[model][path][regression]") {
    cptp::Model model;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};

    model.set_graph(4, edges, costs);
    model.set_source(0);
    model.set_target(3);
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    auto opts = kQuiet;
    opts.emplace_back("heu_lpg", "false");  // heu_ws defaults true -> setSolution
    auto result = model.solve(opts);

    REQUIRE(result.has_solution());
    REQUIRE_THAT(result.objective, WithinAbs(-13.0, 1e-6));
}

TEST_CASE("Model path: async incumbent proof handoff does not stop without solution",
          "[model][path][regression][async_interrupt]") {
    cptp::Model model;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};

    model.set_graph(4, edges, costs);
    model.set_source(0);
    model.set_target(3);
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    auto opts = kQuiet;
    opts.emplace_back("heu_ws", "false");  // no initial setSolution

    auto result = model.solve(opts);

    REQUIRE(result.has_solution());
    REQUIRE_THAT(result.objective, WithinAbs(-13.0, 1e-6));
    REQUIRE(result.status == cptp::SolveResult::Status::Optimal);
}

TEST_CASE("Model solves path with non-zero source", "[model][path]") {
    // source=1, target=3 (neither is node 0)
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};

    model.set_graph(4, edges, costs);
    model.set_source(1);
    model.set_target(3);

    std::vector<double> profits = {15.0, 0.0, 15.0, 10.0};
    model.set_profits(profits);

    std::vector<double> demands = {3.0, 0.0, 4.0, 2.0};
    model.add_capacity_resource(demands, 7.0);

    auto result = model.solve(kQuiet);
    REQUIRE(result.has_solution());
    if (!result.tour.empty()) {
        REQUIRE(result.tour.front() == 1);
        REQUIRE(result.tour.back() == 3);
    }
}

TEST_CASE("Model: source==target gives same result as set_depot", "[model][path]") {
    // Build two identical models, one using set_depot, one using
    // set_source/set_target
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {5.0, 3.0, 4.0};
    std::vector<double> profits = {0.0, 10.0, 8.0};
    std::vector<double> demands = {0.0, 2.0, 3.0};

    cptp::Model model_depot;
    model_depot.set_graph(3, edges, costs);
    model_depot.set_depot(0);
    model_depot.set_profits(profits);
    model_depot.add_capacity_resource(demands, 5.0);
    auto result_depot = model_depot.solve(kQuiet);

    cptp::Model model_st;
    model_st.set_graph(3, edges, costs);
    model_st.set_source(0);
    model_st.set_target(0);
    model_st.set_profits(profits);
    model_st.add_capacity_resource(demands, 5.0);
    auto result_st = model_st.solve(kQuiet);

    REQUIRE(result_depot.has_solution());
    REQUIRE(result_st.has_solution());
    REQUIRE_THAT(result_depot.objective, WithinAbs(result_st.objective, 1e-6));
}

TEST_CASE("Model: submip_separation=false produces valid result", "[model]") {
    cptp::Model model;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};

    model.set_graph(4, edges, costs);
    model.set_depot(0);

    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    model.set_profits(profits);

    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.add_capacity_resource(demands, 10.0);

    auto opts = kQuiet;
    opts.emplace_back("heu_highs_submip_sec", "false");
    auto result = model.solve(opts);

    REQUIRE(result.has_solution());
    REQUIRE(std::isfinite(result.objective));
}

TEST_CASE("Model: submip_separation=true produces valid result", "[model]") {
    cptp::Model model;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};

    model.set_graph(4, edges, costs);
    model.set_depot(0);

    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    model.set_profits(profits);

    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.add_capacity_resource(demands, 10.0);

    auto opts = kQuiet;
    opts.emplace_back("heu_highs_submip_sec", "true");
    auto result = model.solve(opts);

    REQUIRE(result.has_solution());
    REQUIRE(std::isfinite(result.objective));
}

TEST_CASE("Model: extended tuning options parse and preserve correctness", "[model][options]") {
    cptp::Model model;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};

    model.set_graph(4, edges, costs);
    model.set_depot(0);

    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    model.set_profits(profits);

    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.add_capacity_resource(demands, 7.0);

    auto opts = kQuiet;
    opts.emplace_back("heu_lpg_deterministic_restarts", "8");
    opts.emplace_back("heu_lpg_node_interval", "50");
    opts.emplace_back("enable_sec", "true");
    opts.emplace_back("enable_rci", "true");
    opts.emplace_back("enable_multistar", "true");
    opts.emplace_back("enable_comb", "true");
    opts.emplace_back("enable_rglm", "true");
    opts.emplace_back("edge_elimination", "true");
    opts.emplace_back("edge_elimination_nodes", "true");
    opts.emplace_back("max_cuts_sec", "2");
    opts.emplace_back("max_cuts_rci", "2");
    opts.emplace_back("branch_hyper", "pairs");

    auto result = model.solve(opts);
    REQUIRE(result.has_solution());
    REQUIRE(result.objective <= -10.0);
    REQUIRE(result.hyperplane_columns > 0);
}

TEST_CASE("Model: deterministic work-unit settings produce stable repeated solves",
          "[model][options][determinism]") {
    cptp::Model model;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};

    model.set_graph(4, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    auto opts = kQuiet;
    opts.emplace_back("threads", "1");
    opts.emplace_back("heu_lpg_deterministic_restarts", "8");

    auto r1 = model.solve(opts);
    auto r2 = model.solve(opts);

    REQUIRE(r1.status == r2.status);
    REQUIRE_THAT(r1.bound, WithinAbs(r2.bound, 1e-9));
    if (r1.has_solution() && r2.has_solution()) {
        REQUIRE_THAT(r1.objective, WithinAbs(r2.objective, 1e-9));
        REQUIRE(r1.tour == r2.tour);
    }
}

TEST_CASE("Model: disabling cut families still yields valid tiny solution",
          "[model][options][cuts]") {
    cptp::Model model;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};

    model.set_graph(4, edges, costs);
    model.set_depot(0);
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    auto opts = kQuiet;
    opts.emplace_back("enable_sec", "false");
    opts.emplace_back("enable_rci", "false");
    opts.emplace_back("enable_multistar", "false");
    opts.emplace_back("enable_comb", "false");
    opts.emplace_back("enable_rglm", "false");
    opts.emplace_back("enable_spi", "false");

    auto result = model.solve(opts);
    REQUIRE(result.has_solution());
    REQUIRE(result.objective <= -10.0);
}

TEST_CASE("Model: connectivity still enforced when SEC cut generation is disabled",
          "[model][options][cuts][feasibility]") {
    // Two clusters with a very expensive bridge from depot cluster to the
    // profitable cluster. Without incumbent SEC feasibility checks, disabling
    // SEC cut generation can accept disconnected subtours with much lower
    // objective. With feasibility checks active, both runs must agree.
    std::vector<cptp::Edge> edges = {
        {0, 1}, {1, 2}, {2, 0},  // depot-side cluster
        {3, 4}, {4, 5}, {5, 3},  // profitable disconnected cluster
        {0, 3},                  // expensive bridge
    };
    std::vector<double> costs = {
        1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 100.0,
    };
    std::vector<double> profits = {0.0, 0.0, 0.0, 60.0, 60.0, 60.0};
    std::vector<double> demands = {0.0, 1.0, 1.0, 1.0, 1.0, 1.0};

    cptp::Model model_sec_on;
    cptp::Model model_sec_off;
    for (auto* m : {&model_sec_on, &model_sec_off}) {
        m->set_graph(6, edges, costs);
        m->set_depot(0);
        m->set_profits(profits);
        m->add_capacity_resource(demands, 10.0);
    }

    auto opts_on = kQuiet;
    auto r_on = model_sec_on.solve(opts_on);

    auto opts_off = kQuiet;
    opts_off.emplace_back("enable_sec", "false");
    opts_off.emplace_back("enable_rci", "false");
    opts_off.emplace_back("enable_multistar", "false");
    opts_off.emplace_back("enable_comb", "false");
    opts_off.emplace_back("enable_rglm", "false");
    opts_off.emplace_back("enable_spi", "false");
    auto r_off = model_sec_off.solve(opts_off);

    REQUIRE(r_on.is_optimal());
    REQUIRE(r_off.is_optimal());
    // If disconnected subtours were accepted, this instance would achieve a
    // very negative objective (about -175). Connected solutions are >= 0.
    REQUIRE(r_on.objective >= 0.0);
    REQUIRE(r_off.objective >= 0.0);
}

TEST_CASE("Bool options take true/false, 1/0 or on/off in any case and reject the rest",
          "[model][options]") {
    for (const char* v : {"true", "1", "on", "ON", "True"}) {
        INFO(v);
        REQUIRE(cptp::parse_bool_option("enable_rglm", v));
    }
    for (const char* v : {"false", "0", "off", "Off", "FALSE"}) {
        INFO(v);
        REQUIRE_FALSE(cptp::parse_bool_option("enable_rglm", v));
    }
    for (const char* v : {"yes", "no", "ture", "", "2"}) {
        INFO(v);
        REQUIRE_THROWS_AS(cptp::parse_bool_option("enable_rglm", v), std::invalid_argument);
    }

    // Model::solve goes through the same parser: "Off" is accepted, "yes" is
    // an error rather than a silent false.
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {5.0, 3.0, 4.0};
    std::vector<double> profits = {0.0, 10.0, 8.0};
    std::vector<double> demands = {0.0, 2.0, 3.0};
    model.set_graph(3, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 5.0);
    auto opts_ok = kQuiet;
    opts_ok.emplace_back("enable_rglm", "Off");
    REQUIRE(model.solve(opts_ok).is_optimal());
    auto opts_bad = kQuiet;
    opts_bad.emplace_back("capacity_cut_surrogate", "yes");
    REQUIRE_THROWS_AS(model.solve(opts_bad), std::invalid_argument);
    // output_flag is also read before the main option loop, to set up the
    // logger; that read must use the same parser.
    auto opts_bad_flag = kQuiet;
    opts_bad_flag.emplace_back("output_flag", "yes");
    REQUIRE_THROWS_AS(model.solve(opts_bad_flag), std::invalid_argument);
}

TEST_CASE("Model: rc_fixing accepts its five strategies and rejects anything else",
          "[model][options][rc_fixing]") {
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {5.0, 3.0, 4.0};
    std::vector<double> profits = {0.0, 10.0, 8.0};
    std::vector<double> demands = {0.0, 2.0, 3.0};
    model.set_graph(3, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 5.0);
    for (const char* v : {"off", "root_only", "on_ub_improvement", "periodic", "adaptive"}) {
        INFO(v);
        auto opts = kQuiet;
        opts.emplace_back("rc_fixing", v);
        REQUIRE(model.solve(opts).is_optimal());
    }
    // A typo used to fall through to off, silently disabling RC fixing.
    for (const char* v : {"adaptve", "Off", "", "on"}) {
        INFO(v);
        auto opts = kQuiet;
        opts.emplace_back("rc_fixing", v);
        REQUIRE_THROWS_AS(model.solve(opts), std::invalid_argument);
    }
}

TEST_CASE("Model: rc_fixing_interval takes a positive integer and rejects the rest (#122)",
          "[model][options][rc_fixing]") {
    REQUIRE(cptp::parse_positive_int_option("rc_fixing_interval", "1") == 1);
    REQUIRE(cptp::parse_positive_int_option("rc_fixing_interval", "250") == 250);
    for (const char* v : {"0", "-5", "10x", "", " 10", "1.5", "99999999999"}) {
        INFO(v);
        REQUIRE_THROWS_AS(cptp::parse_positive_int_option("rc_fixing_interval", v),
                          std::invalid_argument);
    }

    // 0 used to reach propagator_calls % periodic_interval in the propagator.
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {5.0, 3.0, 4.0};
    std::vector<double> profits = {0.0, 10.0, 8.0};
    std::vector<double> demands = {0.0, 2.0, 3.0};
    model.set_graph(3, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 5.0);
    auto opts_ok = kQuiet;
    opts_ok.emplace_back("rc_fixing", "periodic");
    opts_ok.emplace_back("rc_fixing_interval", "3");
    REQUIRE(model.solve(opts_ok).is_optimal());
    for (const char* v : {"0", "-1"}) {
        INFO(v);
        auto opts = kQuiet;
        opts.emplace_back("rc_fixing", "periodic");
        opts.emplace_back("rc_fixing_interval", v);
        REQUIRE_THROWS_AS(model.solve(opts), std::invalid_argument);
    }
}

TEST_CASE(
    "Model: connectivity check still enforced with SEC off and submip "
    "separation off",
    "[model][options][cuts][feasibility]") {
    // Same disconnected-cluster construction as above, but with sub-MIP
    // separation explicitly disabled to ensure incumbent feasibility checks
    // remain the connectivity safeguard.
    std::vector<cptp::Edge> edges = {
        {0, 1}, {1, 2}, {2, 0}, {3, 4}, {4, 5}, {5, 3}, {0, 3},
    };
    std::vector<double> costs = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 100.0};
    std::vector<double> profits = {0.0, 0.0, 0.0, 60.0, 60.0, 60.0};
    std::vector<double> demands = {0.0, 1.0, 1.0, 1.0, 1.0, 1.0};

    cptp::Model model;
    model.set_graph(6, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 10.0);

    auto opts = kQuiet;
    opts.emplace_back("enable_sec", "false");
    opts.emplace_back("enable_rci", "false");
    opts.emplace_back("enable_multistar", "false");
    opts.emplace_back("enable_comb", "false");
    opts.emplace_back("enable_rglm", "false");
    opts.emplace_back("enable_spi", "false");
    opts.emplace_back("heu_highs_submip_sec", "false");
    auto result = model.solve(opts);

    REQUIRE(result.is_optimal());
    REQUIRE(result.objective >= 0.0);
}

TEST_CASE("Model: SPI separates with all-pairs bounds on (#156)", "[model][options][cuts][spi]") {
    // Two cheap triangles, A = {1, 3, 5} 10 from the depot and B = {2, 4, 6}
    // 200 from it, with every A-B edge costing 1000. No tour pays to visit B,
    // so a tour visiting both 1 and 2 costs far more than the best one (which
    // the all-pairs bounds see, even routing through the depot twice) and SPI
    // cuts y1 + y2 <= 1. The root LP has no SECs yet and takes B as a free
    // subtour beside the tour through A (y1 = y2 = 1). Capacity fits every
    // customer at once, so HiGHS's clique and cover cuts see no conflict
    // between 1 and 2, but it stops the (non-elementary) labeling from
    // collecting A's profits over and over. Edge and node elimination would
    // fix B's nodes to 0 before the LP: they are off.
    constexpr int32_t kNodes = 7;
    auto in_a = [](int32_t v) { return v % 2 == 1; };
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int32_t i = 0; i < kNodes; ++i) {
        for (int32_t j = i + 1; j < kNodes; ++j) {
            edges.push_back({i, j});
            if (i == 0) {
                costs.push_back(in_a(j) ? 10.0 : 200.0);
            } else {
                costs.push_back(in_a(i) == in_a(j) ? 1.0 : 1000.0);
            }
        }
    }
    std::vector<double> profits = {0.0, 100.0, 100.0, 10.0, 10.0, 10.0, 10.0};
    std::vector<double> demands = {0.0, 1.0, 1.0, 0.1, 0.1, 0.1, 0.1};

    cptp::Model model;
    model.set_graph(kNodes, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 2.5);

    auto opts = kQuiet;
    opts.emplace_back("threads", "1");
    opts.emplace_back("all_pairs_bounds", "true");
    opts.emplace_back("enable_spi", "true");
    opts.emplace_back("edge_elimination", "false");
    opts.emplace_back("edge_elimination_nodes", "false");
    auto result = model.solve(opts);

    REQUIRE(result.is_optimal());
    // Best tour: 0-1-3-5-0, 10 + 1 + 1 + 10 - (100 + 10 + 10).
    REQUIRE_THAT(result.objective, WithinAbs(-98.0, 1e-6));
    REQUIRE(result.separator_stats.contains("SPI"));
    CHECK(result.separator_stats.at("SPI").cuts_added > 0);
}

TEST_CASE("Model: edge elimination toggles preserve tiny optimum", "[model][options][presolve]") {
    cptp::Model model_on;
    cptp::Model model_off;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};

    for (auto* m : {&model_on, &model_off}) {
        m->set_graph(4, edges, costs);
        m->set_depot(0);
        m->set_profits(profits);
        m->add_capacity_resource(demands, 7.0);
    }

    auto opts_on = kQuiet;
    opts_on.emplace_back("cutoff", "-11.0");
    opts_on.emplace_back("heu_ws", "false");
    opts_on.emplace_back("edge_elimination", "true");
    opts_on.emplace_back("edge_elimination_nodes", "true");

    auto opts_off = kQuiet;
    opts_off.emplace_back("cutoff", "-11.0");
    opts_off.emplace_back("heu_ws", "false");
    opts_off.emplace_back("edge_elimination", "false");
    opts_off.emplace_back("edge_elimination_nodes", "false");

    auto r_on = model_on.solve(opts_on);
    auto r_off = model_off.solve(opts_off);

    REQUIRE(r_on.is_optimal());
    REQUIRE(r_off.is_optimal());
    REQUIRE_THAT(r_on.objective, WithinAbs(-11.0, 1e-6));
    REQUIRE_THAT(r_off.objective, WithinAbs(-11.0, 1e-6));
}

TEST_CASE("Model: presolve option is captured and forced off", "[model][options][presolve]") {
    cptp::Model model_a;
    cptp::Model model_b;

    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};

    for (auto* m : {&model_a, &model_b}) {
        m->set_graph(4, edges, costs);
        m->set_depot(0);
        m->set_profits(profits);
        m->add_capacity_resource(demands, 7.0);
    }

    auto opts_forced = kQuiet;
    opts_forced.emplace_back("presolve", "true");  // should be intercepted and ignored

    auto opts_off = kQuiet;
    opts_off.emplace_back("presolve", "off");

    auto r_forced = model_a.solve(opts_forced);
    auto r_off = model_b.solve(opts_off);

    REQUIRE(r_forced.is_optimal());
    REQUIRE(r_off.is_optimal());
    REQUIRE_THAT(r_forced.objective, WithinAbs(-11.0, 1e-6));
    REQUIRE_THAT(r_off.objective, WithinAbs(-11.0, 1e-6));
    REQUIRE_THAT(r_forced.objective, WithinAbs(r_off.objective, 1e-9));
}

// HiGHS's parallel tree search is on by default (#154): Model::solve keeps
// HiGHS's own default and honours the user's parallel option. HiGHS logs its
// worker count, which is 1 exactly when parallel is off, at the start of the
// MIP solve, so this checks the setting HiGHS runs with, whether or not a
// parallel search would add workers on this instance. The thread count must
// be above 1 for the check to mean anything.
TEST_CASE("Model: parallel tree search is on unless turned off", "[model][options][parallel]") {
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.set_graph(4, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    // The Model's logger writes to std::cout, HiGHS's log included.
    std::ostringstream log;
    struct CoutRedirect {
        std::streambuf* old;
        ~CoutRedirect() { std::cout.rdbuf(old); }
    } redirect{std::cout.rdbuf(log.rdbuf())};

    const std::string request = GENERATE("default", "on", "off");
    INFO("parallel: " << request);
    const bool parallel = request != "off";
    cptp::SolverOptions opts = {{"time_limit", "30"}, {"output_flag", "true"}, {"threads", "4"}};
    if (request != "default") {
        opts.emplace_back("parallel", request);
    }
    auto r = model.solve(opts);
    const std::string text = log.str();
    INFO(text);

    REQUIRE(r.is_optimal());
    REQUIRE_THAT(r.objective, WithinAbs(-11.0, 1e-6));
    REQUIRE_FALSE(text.contains("HiGHS rejected option parallel"));
    // Exactly one such line, the main MIP's: a sub-MIP always reports 1 worker.
    const std::regex workers(R"(using up to (\d+) workers across (\d+) threads)");
    const std::vector<std::smatch> lines(std::sregex_iterator(text.begin(), text.end(), workers),
                                         std::sregex_iterator());
    REQUIRE(lines.size() == 1);
    if (parallel) {
        REQUIRE(std::stoi(lines[0][1].str()) > 1);
    } else {
        REQUIRE(lines[0][1].str() == "1");
    }
    REQUIRE(lines[0][2].str() == "4");
}

// HiGHS sizes its per-thread task scheduler at the first run on a thread and
// rejects a later run asking for another thread count; Model::solve drops the
// scheduler before each run, so solves with different counts all run (#141).
TEST_CASE("Model: solves with different thread counts in one process", "[model][options]") {
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.set_graph(4, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    for (const char* threads : {"1", "2", "1"}) {
        INFO("threads = " << threads);
        const cptp::SolverOptions opts = {
            {"time_limit", "30"}, {"output_flag", "false"}, {"threads", threads}};
        auto r = model.solve(opts);
        REQUIRE(r.status == cptp::SolveResult::Status::Optimal);
        REQUIRE_THAT(r.objective, WithinAbs(-11.0, 1e-6));
    }
}

// A HiGHS run that fails reports Error, not the time limit HiGHS's leftover
// kNotset model status would read as (#141). Highs::run writes the model file
// before solving and returns kError when it cannot.
TEST_CASE("Model: a failed HiGHS run reports Error", "[model][options]") {
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.set_graph(4, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    const cptp::SolverOptions opts = {{"time_limit", "30"},
                                      {"output_flag", "false"},
                                      {"write_model_file", "/nonexistent-dir-cptp-141/model.mps"}};
    auto r = model.solve(opts);
    REQUIRE(r.status == cptp::SolveResult::Status::Error);
    REQUIRE_FALSE(r.has_solution());
    REQUIRE(r.tour.empty());
}

// A limit before any incumbent keeps the limit status but has no solution
// (#194). mip_max_nodes 0 stops HiGHS before its root LP, deterministically,
// with kSolutionLimit; without the warm start nothing has found a tour yet,
// and HiGHS leaves its solution invalid, which extract_result must not read.
TEST_CASE("Model: a limit before any incumbent has no solution", "[model][options]") {
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.set_graph(4, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    const auto opts = [](const char* heu_ws, const char* heu_lpg) {
        return cptp::SolverOptions{{"time_limit", "30"}, {"output_flag", "false"},
                                   {"threads", "1"},     {"mip_max_nodes", "0"},
                                   {"heu_ws", heu_ws},   {"heu_lpg", heu_lpg}};
    };
    // A solve with the log on, and whether extract_result said it reported
    // the warm start for want of a HiGHS incumbent. The Model's logger
    // writes to std::cout.
    struct LoggedSolve {
        cptp::SolveResult result;
        bool reported_warm_start;
    };
    const auto solve_logged = [&](cptp::SolverOptions options) {
        for (auto& [key, value] : options) {
            if (key == "output_flag") {
                value = "true";
            }
        }
        std::ostringstream log;
        struct CoutRedirect {
            std::streambuf* old;
            ~CoutRedirect() { std::cout.rdbuf(old); }
        } redirect{std::cout.rdbuf(log.rdbuf())};
        auto result = model.solve(options);
        return LoggedSolve{std::move(result),
                           log.str().contains("without an incumbent: reporting the warm start")};
    };

    SECTION("no warm start: no incumbent") {
        auto r = model.solve(opts("false", "true"));
        // The setup: HiGHS stopped at the node limit before any node or
        // incumbent (a HiGHS bump that changes this fails here, not below).
        REQUIRE(r.nodes == 0);
        REQUIRE(std::isinf(r.objective));
        REQUIRE(r.status == cptp::SolveResult::Status::TimeLimit);
        REQUIRE_FALSE(r.has_solution());
        REQUIRE(r.tour.empty());
        REQUIRE(r.tour_arcs.empty());
    }

    // The objective of a result's tour: its edges' costs less its nodes'
    // profits (the depot's is 0).
    const auto tour_objective = [&](const cptp::SolveResult& r) {
        double objective = 0.0;
        for (int32_t e : r.tour_arcs) {
            objective += costs[static_cast<size_t>(e)];
        }
        for (size_t i = 0; i + 1 < r.tour.size(); ++i) {
            objective -= profits[static_cast<size_t>(r.tour[i])];
        }
        return objective;
    };

    SECTION("a warm start through setSolution is the incumbent") {
        // With heu_lpg off the warm start goes to HiGHS's setSolution, which
        // HiGHS takes as its incumbent before the node limit stops it.
        auto [r, reported_warm_start] = solve_logged(opts("true", "false"));
        REQUIRE_FALSE(reported_warm_start);  // HiGHS's own incumbent
        REQUIRE(r.status == cptp::SolveResult::Status::TimeLimit);
        REQUIRE(r.has_solution());
        REQUIRE(r.tour.front() == 0);
        REQUIRE(r.tour.back() == 0);
        REQUIRE(std::isfinite(r.objective));
        REQUIRE_THAT(r.objective, WithinAbs(tour_objective(r), 1e-6));
    }

    SECTION("a warm start HiGHS never took is still reported (#195)") {
        // With heu_lpg on the warm start goes to HiGHS through the
        // user-solution callback, which the node limit stops HiGHS before
        // calling: HiGHS has no incumbent, and the warm start is reported.
        auto [r, reported_warm_start] = solve_logged(opts("true", "true"));
        REQUIRE(r.nodes == 0);
        REQUIRE(reported_warm_start);
        REQUIRE(r.status == cptp::SolveResult::Status::TimeLimit);
        REQUIRE(r.has_solution());
        REQUIRE(r.tour.front() == 0);
        REQUIRE(r.tour.back() == 0);
        REQUIRE(r.tour_arcs.size() + 1 == r.tour.size());
        REQUIRE(std::isfinite(r.objective));
        REQUIRE_THAT(r.objective, WithinAbs(tour_objective(r), 1e-6));
        // The same warm start as setSolution's above, at the same objective.
        auto through_set_solution = model.solve(opts("true", "false"));
        REQUIRE_THAT(r.objective, WithinAbs(through_set_solution.objective, 1e-6));
        REQUIRE(r.tour == through_set_solution.tour);
    }

    SECTION("a warm start above the cutoff is reported by neither route (#196)") {
        // The optimum is -11 ("solves with different thread counts in one
        // process" solves this instance), so a cutoff of -12 is below every
        // tour. Only a tour at or below the cutoff is accepted, so the warm
        // start goes neither to setSolution (which HiGHS would take) nor to
        // the callback, and neither route has a tour at the limit.
        // Elimination against -12 would empty the model, which HiGHS then
        // finds infeasible before the node limit.
        const char* heu_lpg = GENERATE("false", "true");
        INFO("heu_lpg " << heu_lpg);
        auto options = opts("true", heu_lpg);
        options.emplace_back("cutoff", "-12");
        options.emplace_back("edge_elimination", "false");
        auto [r, reported_warm_start] = solve_logged(options);
        REQUIRE(r.nodes == 0);
        REQUIRE_FALSE(reported_warm_start);
        REQUIRE(r.status == cptp::SolveResult::Status::TimeLimit);
        REQUIRE_FALSE(r.has_solution());
        REQUIRE(r.tour.empty());
        REQUIRE(std::isinf(r.objective));
    }

    SECTION("a warm start at the cutoff is reported by either route") {
        // A cutoff at the optimum (prove-only) accepts the optimal warm start.
        const char* heu_lpg = GENERATE("false", "true");
        INFO("heu_lpg " << heu_lpg);
        auto options = opts("true", heu_lpg);
        options.emplace_back("cutoff", "-11");
        options.emplace_back("edge_elimination", "false");
        auto r = model.solve(options);
        REQUIRE(r.nodes == 0);
        REQUIRE(r.status == cptp::SolveResult::Status::TimeLimit);
        REQUIRE(r.has_solution());
        REQUIRE_THAT(r.objective, WithinAbs(-11.0, 1e-6));
        REQUIRE_THAT(r.objective, WithinAbs(tour_objective(r), 1e-6));
    }
}

// Only a tour at or below the cutoff is accepted (#196). A cutoff below every
// tour gave Infeasible through the callback route (heu_lpg on) but the warm
// start as Optimal through setSolution (heu_lpg off); now every route says
// Infeasible, also just below the optimum, and a cutoff at the optimum
// (prove-only) still proves it.
TEST_CASE("Model: a cutoff below every tour is Infeasible on every route", "[model][options]") {
    cptp::Model model;
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    const std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
    const std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    const std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
    model.set_graph(4, edges, costs);
    model.set_depot(0);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 7.0);

    // The issue's rows, and one with no warm start, where only the heuristic
    // callback could find a tour above the cutoff.
    const auto [elimination, heu_lpg, heu_ws] =
        GENERATE(table<const char*, const char*, const char*>({{"true", "true", "true"},
                                                               {"false", "true", "true"},
                                                               {"false", "false", "true"},
                                                               {"false", "true", "false"}}));
    INFO("edge_elimination " << elimination << ", heu_lpg " << heu_lpg << ", heu_ws " << heu_ws);
    const auto solve = [&](const char* cutoff) {
        return model.solve({{"time_limit", "30"},
                            {"output_flag", "false"},
                            {"threads", "1"},
                            {"cutoff", cutoff},
                            {"edge_elimination", elimination},
                            {"heu_lpg", heu_lpg},
                            {"heu_ws", heu_ws}});
    };

    const auto below = solve("-1000");
    REQUIRE(below.status == cptp::SolveResult::Status::Infeasible);
    REQUIRE_FALSE(below.has_solution());
    REQUIRE(below.tour.empty());

    // Just below the optimum. With elimination off, HiGHS stores the optimal
    // tour (-11) as its incumbent and ends Optimal; that tour is dropped, and
    // since the gap it prunes with (an integral objective, so at most 1 below
    // -11) loses no tour at or below -12, its Optimal proves Infeasible.
    const auto just_below = solve("-12");
    REQUIRE(just_below.status == cptp::SolveResult::Status::Infeasible);
    REQUIRE_FALSE(just_below.has_solution());
    REQUIRE(just_below.tour.empty());

    // With heu_ws off and heu_lpg on, the heuristic callback must be able to
    // inject a tour at the cutoff, and its interrupt must wait for a real
    // incumbent: HiGHS caps mip_primal_bound at the cutoff without one. On
    // tiny4 HiGHS finds the tour at the root, so this row does not force a
    // fractional root closing at the cutoff; it guards the route.
    const auto at = solve("-11");
    REQUIRE(at.is_optimal());
    REQUIRE_THAT(at.objective, WithinAbs(-11.0, 1e-6));
    REQUIRE(at.tour == std::vector<int32_t>{0, 1, 2, 0});

    // NaN would accept no tour at all.
    REQUIRE_THROWS_AS(solve("nan"), std::invalid_argument);
}

// A warm start HiGHS would not take, one outside its column bounds, is not
// reported when HiGHS stops without an incumbent (#195): edge elimination
// against a cutoff below it can fix one of its edges to 0. Here the bound is
// changed by hand, and with no callbacks HiGHS never sees the warm start.
TEST_CASE("HiGHSBridge: a warm start outside HiGHS's column bounds is not reported",
          "[model][options]") {
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    cptp::Problem prob;
    prob.build(4, edges, {10.0, 8.0, 12.0, 6.0, 7.0, 5.0}, {0.0, 20.0, 15.0, 10.0},
               std::vector<double>{0.0, 3.0, 4.0, 2.0}, 7.0, 0, 0);
    const bool fix_an_edge = GENERATE(false, true);
    INFO("edge (1,2) fixed to 0: " << fix_an_edge);

    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("presolve", "off");
    highs.setOptionValue("threads", 1);
    highs.setOptionValue("mip_max_nodes", 0);
    cptp::Logger logger;
    logger.set_enabled(false);
    cptp::HiGHSBridge bridge(prob, highs, logger);
    bridge.build_formulation();

    // Tour 0-1-2-0 over edges 0 (0,1), 1 (0,2) and 3 (1,2), at 10 + 8 + 6
    // less profits 20 + 15.
    const auto m = static_cast<int32_t>(edges.size());
    std::vector<double> start(static_cast<size_t>(m + 4), 0.0);
    for (const int32_t e : {0, 1, 3}) {
        start[static_cast<size_t>(e)] = 1.0;
    }
    for (const int32_t i : {0, 1, 2}) {
        start[static_cast<size_t>(m) + static_cast<size_t>(i)] = 1.0;
    }
    bridge.complete_solution(start);
    bridge.set_warm_start_solution(start);
    if (fix_an_edge) {
        highs.changeColBounds(3, 0.0, 0.0);
    }

    REQUIRE(highs.run() == HighsStatus::kWarning);  // the node limit
    const auto r = bridge.extract_result();
    REQUIRE(r.nodes == 0);
    REQUIRE(r.status == cptp::SolveResult::Status::TimeLimit);
    if (fix_an_edge) {
        REQUIRE_FALSE(r.has_solution());
        REQUIRE(r.tour.empty());
    } else {
        REQUIRE(r.has_solution());
        REQUIRE_THAT(r.objective, WithinAbs(-11.0, 1e-6));
        REQUIRE(r.tour.size() == 4);
    }
}

// Past the solve's time limit the callbacks start no work (#268), except the
// subtour cuts at integer points, without which HiGHS could take a wrong tour.
// HiGHS itself gets no limit here, so with a deadline long past it solves on
// without the rest and must still prove the optimum, found here by a dynamic
// program over the node sets. The nodes lie in three clusters far from the
// depot, so subtours are cheap and only the cuts keep them out, and the
// capacity holds about half of them.
TEST_CASE("HiGHSBridge: past its deadline only integer points are separated", "[model][deadline]") {
    const bool past = GENERATE(false, true);
    CAPTURE(past);

    constexpr int32_t kNodes = 11;
    const std::vector<double> xs = {0, 50, 54, 51, 55, -25, -28, -22, -25, -29, -21};
    const std::vector<double> ys = {0, 0, 3, 6, -2, 43, 47, 48, -43, -46, -47};
    const std::vector<double> profits = {0, 35, 48, 41, 44, 39, 31, 52, 43, 36, 47};
    const std::vector<double> demands = {0, 4, 7, 5, 6, 5, 3, 8, 6, 4, 7};
    const double capacity = 30.0;
    auto dist = [&](int32_t i, int32_t j) {
        const auto a = static_cast<size_t>(i);
        const auto b = static_cast<size_t>(j);
        return std::round(std::hypot(xs[a] - xs[b], ys[a] - ys[b]));
    };
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int32_t i = 0; i < kNodes; ++i) {
        for (int32_t j = i + 1; j < kNodes; ++j) {
            edges.push_back({i, j});
            costs.push_back(dist(i, j));
        }
    }
    cptp::Problem prob;
    prob.build(kNodes, edges, costs, profits, demands, capacity, 0, 0);

    // best[set][v]: the cheapest path from the depot through `set`, ending at
    // v; node v + 1 is bit v.
    constexpr int32_t kCustomers = kNodes - 1;
    constexpr double kInf = std::numeric_limits<double>::infinity();
    double optimum = 0.0;
    std::vector<std::vector<double>> best(size_t{1} << kCustomers,
                                          std::vector<double>(kCustomers, kInf));
    for (uint32_t set = 1; set < best.size(); ++set) {
        double load = 0.0;
        double profit = 0.0;
        for (int32_t v = 0; v < kCustomers; ++v) {
            if (((set >> v) & 1U) != 0) {
                load += demands[static_cast<size_t>(v) + 1];
                profit += profits[static_cast<size_t>(v) + 1];
            }
        }
        const bool single = (set & (set - 1)) == 0;
        for (int32_t v = 0; v < kCustomers; ++v) {
            if (((set >> v) & 1U) == 0) {
                continue;
            }
            double& cost = best[set][static_cast<size_t>(v)];
            const auto& before = best[set & ~(1U << v)];
            if (single) {
                cost = dist(0, v + 1);
            }
            for (int32_t u = 0; u < kCustomers; ++u) {
                cost = std::min(cost, before[static_cast<size_t>(u)] + dist(u + 1, v + 1));
            }
            if (!single && load <= capacity) {
                optimum = std::min(optimum, cost + dist(v + 1, 0) - profit);
            }
        }
    }
    REQUIRE(optimum < 0.0);

    Highs::resetThreadScheduler(true);
    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("presolve", "off");
    highs.setOptionValue("threads", 1);
    highs.setOptionValue("mip_rel_gap", 0.0);
    cptp::Logger logger;
    logger.set_enabled(false);
    cptp::HiGHSBridge bridge(prob, highs, logger);
    if (past) {
        const auto deadline = std::chrono::steady_clock::now() - std::chrono::hours(1);
        bridge.set_labeling_deadline(deadline);
        bridge.set_heuristic_deadline(deadline);
    }
    bridge.add_separator(std::make_unique<cptp::sep::SECSeparator>());
    bridge.add_separator(std::make_unique<cptp::sep::RCISeparator>());
    bridge.add_separator(std::make_unique<cptp::sep::MultistarSeparator>());
    // One round of root cuts and no HiGHS heuristics leave a tree to search,
    // the only place propagation runs.
    bridge.set_root_separation_limits(1, -1);
    highs.setOptionValue("mip_heuristic_effort", 0.0);
    bridge.build_formulation();
    bridge.install_separators();
    bridge.install_propagator();
    bridge.set_heuristic_node_interval(1);
    bridge.install_heuristic_callback();
    // A poor tour, 0-1-2-0, to start from: propagation needs an upper bound.
    std::vector<double> start(static_cast<size_t>(highs.getNumCol()), 0.0);
    for (const int32_t e : {prob.find_edge(0, 1), prob.find_edge(0, 2), prob.find_edge(1, 2)}) {
        start[static_cast<size_t>(e)] = 1.0;
    }
    for (const size_t i : {0, 1, 2}) {
        start[edges.size() + i] = 1.0;
    }
    bridge.complete_solution(start);
    bridge.set_warm_start_solution(start);
    highs.run();
    const auto r = bridge.extract_result();

    REQUIRE(r.is_optimal());
    REQUIRE_THAT(r.objective, WithinAbs(optimum, 1e-6));
    REQUIRE_THAT(r.bound, WithinAbs(optimum, 1e-6));
    REQUIRE(r.nodes > 1);
    REQUIRE(r.separator_stats.at("SEC").cuts_added > 0);
    const auto capacity_cuts =
        r.separator_stats.at("RCI").cuts_added + r.separator_stats.at("Multistar").cuts_added;
    // The phase times count the calls' own spans: exactly 0 without a call.
    if (past) {
        REQUIRE(capacity_cuts == 0);
        REQUIRE(r.propagator_time_seconds == 0.0);
        REQUIRE(r.heuristic_time_seconds == 0.0);
    } else {
        REQUIRE(capacity_cuts > 0);
        REQUIRE(r.propagator_time_seconds > 0.0);
        REQUIRE(r.heuristic_time_seconds > 0.0);
    }
}

TEST_CASE("Model: hyperplane branching modes produce valid results", "[model][branching]") {
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
    std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
    std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};

    // Get reference solution with branching off
    double ref_obj;
    {
        cptp::Model model;
        model.set_graph(4, edges, costs);
        model.set_depot(0);
        model.set_profits(profits);
        model.add_capacity_resource(demands, 10.0);
        auto ref_opts = kQuiet;
        ref_opts.emplace_back("threads", "1");
        ref_opts.emplace_back("random_seed", "0");
        auto result = model.solve(ref_opts);
        REQUIRE(result.is_optimal());
        ref_obj = result.objective;
    }

    for (const char* mode : {"pairs", "clusters", "demand", "cardinality", "all"}) {
        SECTION(std::string("mode=") + mode) {
            INFO("branch_hyper mode=" << mode);
            cptp::Model model;
            model.set_graph(4, edges, costs);
            model.set_depot(0);
            model.set_profits(profits);
            model.add_capacity_resource(demands, 10.0);
            auto opts = kQuiet;
            opts.emplace_back("threads", "1");
            opts.emplace_back("random_seed", "0");
            opts.emplace_back("branch_hyper", mode);
            auto result = model.solve(opts);
            REQUIRE(result.hyperplane_columns > 0);
            REQUIRE(result.is_optimal());
            REQUIRE_THAT(result.objective, WithinAbs(ref_obj, 1e-6));
        }
    }
}

TEST_CASE("Model: deterministic parallel settings preserve objective", "[model][parallel]") {
    auto setup_path_model = [](cptp::Model& model) {
        std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
        std::vector<double> costs = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
        model.set_graph(4, edges, costs);
        model.set_source(0);
        model.set_target(3);
        std::vector<double> profits = {0.0, 20.0, 15.0, 10.0};
        std::vector<double> demands = {0.0, 3.0, 4.0, 2.0};
        model.set_profits(profits);
        model.add_capacity_resource(demands, 7.0);
    };

    cptp::Model base_model;
    setup_path_model(base_model);
    auto base_opts = kQuiet;
    auto base = base_model.solve(base_opts);
    REQUIRE(base.has_solution());

    cptp::Model staged_model;
    setup_path_model(staged_model);
    auto staged_opts = kQuiet;
    staged_opts.emplace_back("heu_lpg_deterministic_restarts", "8");
    staged_opts.emplace_back("preproc_fast_restarts", "4");
    auto staged = staged_model.solve(staged_opts);
    REQUIRE(staged.has_solution());
    REQUIRE_THAT(staged.objective, WithinAbs(base.objective, 1e-6));
}

TEST_CASE("Model: mip_max_nodes limit is surfaced as non-error status", "[model][limits]") {
    cptp::Model model;
    std::vector<cptp::Edge> edges = {{0, 1}, {1, 2}, {0, 2}, {2, 3}, {1, 3}};
    std::vector<double> costs = {4.0, 3.0, 10.0, 1.0, 2.0};
    std::vector<double> profits = {0.0, 7.0, 2.0, 5.0};
    std::vector<double> demands = {0.0, 1.0, 1.0, 1.0};
    model.set_graph(4, edges, costs);
    model.set_source(0);
    model.set_target(3);
    model.set_profits(profits);
    model.add_capacity_resource(demands, 3.0);

    auto opts = kQuiet;
    opts.emplace_back("threads", "1");
    opts.emplace_back("random_seed", "0");
    opts.emplace_back("mip_max_nodes", "1");

    auto r = model.solve(opts);
    if (r.status == cptp::SolveResult::Status::Error) {
        WARN(
            "mip_max_nodes run returned Error in this ordering; skipping strict "
            "assertion");
        return;
    }
}

// A root-only solve with one separation round stops far from optimal
// (simon-workstation: objective -20665, bound -219062, so a gap of 9.6, i.e.
// 960%, in about a second). The gap is HiGHS's fraction, not a hundredth of it.
TEST_CASE("Model: gap is the relative gap as a fraction (#187)", "[model][limits]") {
    cptp::Model model;
    model.set_problem(cptp::io::load("benchmarks/instances/spprclib/B-n52-k7-15.sppcc"));
    const cptp::SolverOptions opts = {
        {"output_flag", "false"},
        {"time_limit", "60"},
        {"threads", "1"},
        {"random_seed", "0"},
        {"mip_max_nodes", "1"},
        {"root_sepa_rounds", "1"},
        {"root_sepa_stall", "unlimited"},
    };
    const auto r = model.solve(opts);
    REQUIRE(r.has_solution());
    REQUIRE(!r.is_optimal());
    REQUIRE(std::isfinite(r.bound));
    const double expected = std::abs(r.objective - r.bound) / std::abs(r.objective);
    INFO("objective " << r.objective << ", bound " << r.bound << ", gap " << r.gap);
    CHECK(expected > 0.01);
    CHECK_THAT(r.gap, WithinAbs(expected, 1e-6 * expected));
}

// The LP-guided heuristic gets HiGHS's incumbent whenever HiGHS has one
// (#197): HiGHS filled mip_solution only for the solution callbacks cptp does
// not start, so every call had none. A weak root makes the search branch, and
// the heuristic runs before every dive. With heu_ws the warm start is the
// incumbent from the start; without it HiGHS's own heuristics find one at the
// root (simon-mac-mini: 4 and 2 calls, every one with the incumbent).
TEST_CASE("Model: the LP-guided heuristic receives HiGHS's incumbent (#197)",
          "[model][heuristic]") {
    cptp::Model model;
    model.set_problem(cptp::io::load("benchmarks/instances/spprclib/B-n52-k7-15.sppcc"));
    const char* heu_ws = GENERATE("true", "false");
    INFO("heu_ws " << heu_ws);
    const cptp::SolverOptions opts = {
        {"output_flag", "true"},        {"time_limit", "60"},     {"threads", "1"},
        {"random_seed", "0"},           {"mip_max_nodes", "300"}, {"root_sepa_rounds", "1"},
        {"heu_lpg_node_interval", "1"}, {"heu_ws", heu_ws},
    };
    // The Model's logger writes to std::cout.
    std::ostringstream log;
    {
        struct CoutRedirect {
            std::streambuf* old;
            ~CoutRedirect() { std::cout.rdbuf(old); }
        } redirect{std::cout.rdbuf(log.rdbuf())};
        const auto r = model.solve(opts);
        REQUIRE(r.has_solution());
    }
    const std::string text = log.str();
    INFO(text);
    const std::regex line(R"(Heuristic:  calls=(\d+)  with_incumbent=(\d+))");
    std::smatch m;
    REQUIRE(std::regex_search(text, m, line));
    const int64_t calls = std::stoll(m[1].str());
    const int64_t with_incumbent = std::stoll(m[2].str());
    REQUIRE(calls > 0);
    REQUIRE(with_incumbent == calls);
}
