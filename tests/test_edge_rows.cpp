// Edge resource rows sum_e l^r_e x_e + sum_i a^r_i y_i <= L_r (#242).

#include "core/io.h"
#include "core/problem.h"
#include "Highs.h"
#include "model/highs_bridge.h"
#include "model/model.h"
#include "util/logger.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <regex>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Catch::Matchers::WithinAbs;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

// tiny4: complete graph on depot 0 and customers 1..3, one capacity row with
// Q = 7. Its optimum is the tour 0-1-2-0 over edges 0, 1 and 3 at -11.
const std::vector<cptp::Edge> kTinyEdges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
const std::vector<double> kTinyCosts = {10.0, 8.0, 12.0, 6.0, 7.0, 5.0};
const std::vector<double> kTinyProfits = {0.0, 20.0, 15.0, 10.0};
const std::vector<double> kTinyDemands = {0.0, 3.0, 4.0, 2.0};

// An edge row that forbids edge (1, 2), the optimum's: the best tour left is
// 0-1-3-0 at 10 + 7 + 12 - 30 = -1 (0-1-3-2-0 breaks the capacity row).
const std::vector<double> kForbid12 = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};

void set_tiny(cptp::Model& model) {
    model.set_graph(4, kTinyEdges, kTinyCosts);
    model.set_depot(0);
    model.set_profits(kTinyProfits);
    model.add_capacity_resource(kTinyDemands, 7.0);
}

/// A tour or s-t path as the model's columns, with its objective.
struct Route {
    std::vector<double> x;
    std::vector<double> y;
    double objective = kInf;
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

/// Calls visit on every tour from the depot (source == target), two-node
/// tours over one edge twice included, or every simple source-target path,
/// each once per direction.
template <typename Visit>
void enumerate_routes(const cptp::Problem& prob, Visit&& visit) {
    const auto& g = prob.graph();
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const int32_t target = prob.target();
    Route route;
    route.x.assign(static_cast<size_t>(prob.num_edges()), 0.0);
    route.y.assign(static_cast<size_t>(n), 0.0);
    route.y[source] = 1.0;
    int32_t edges_used = 0;
    auto extend = [&](auto&& self, int32_t u) -> void {
        if (!prob.is_tour() && u == target) {
            visit(route);
            return;
        }
        for (auto e : g.incident_edges(u)) {
            const int32_t w = g.other_endpoint(e, u);
            if (prob.is_tour() && w == source) {
                // Close the tour: over the path's one edge again, or a new one.
                if (edges_used == 0) {
                    continue;
                }
                if (edges_used == 1 && route.x[e] == 0.0) {
                    continue;  // a two-node tour returns over its own edge
                }
                route.x[e] += 1.0;
                visit(route);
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
}

/// The best route by enumeration, optionally ignoring the edge rows; objective
/// kInf when there is none.
Route brute_force(const cptp::Problem& prob, bool with_edge_rows) {
    Route best;
    enumerate_routes(prob, [&](const Route& r) {
        for (int32_t k = 0; k < prob.num_capacities(); ++k) {
            double load = 0.0;
            for (int32_t i = 0; i < prob.num_nodes(); ++i) {
                load += prob.demand(k, i) * r.y[i];
            }
            if (load > prob.capacity(k) + 1e-9) {
                return;
            }
        }
        if (with_edge_rows) {
            for (const auto& row : prob.edge_rows()) {
                if (row_activity(row, r) > row.limit + 1e-9) {
                    return;
                }
            }
        }
        double objective = 0.0;
        for (int32_t e = 0; e < prob.num_edges(); ++e) {
            objective += prob.edge_cost(e) * r.x[e];
        }
        for (int32_t i = 0; i < prob.num_nodes(); ++i) {
            objective -= prob.profit(i) * r.y[i];
        }
        if (objective < best.objective - 1e-9) {
            best = r;
            best.objective = objective;
        }
    });
    return best;
}

/// The columns of a result's route: its edges once, a tour's single edge
/// twice, and its nodes.
Route result_route(const cptp::Problem& prob, const cptp::SolveResult& result) {
    Route r;
    r.x.assign(static_cast<size_t>(prob.num_edges()), 0.0);
    r.y.assign(static_cast<size_t>(prob.num_nodes()), 0.0);
    const double times = (prob.is_tour() && result.tour_arcs.size() == 1) ? 2.0 : 1.0;
    for (int32_t e : result.tour_arcs) {
        r.x[e] = times;
    }
    for (int32_t i : result.tour) {
        r.y[i] = 1.0;
    }
    return r;
}

}  // namespace

TEST_CASE("Edge rows: Problem keeps them and fills empty node amounts", "[edge_rows]") {
    cptp::Problem prob;
    std::vector<cptp::EdgeResourceRow> rows = {{kForbid12, {}, 0.0},
                                               {{1, 2, 3, 4, 5, 6}, {0, 1, 1, 1}, 20.0}};
    prob.build(4, kTinyEdges, kTinyCosts, kTinyProfits, {kTinyDemands}, {7.0}, 0, 0, rows);
    REQUIRE(prob.num_edge_rows() == 2);
    REQUIRE(prob.edge_row(0).edge_amounts == kForbid12);
    REQUIRE(prob.edge_row(0).node_amounts == std::vector<double>(4, 0.0));
    REQUIRE(prob.edge_row(1).node_amounts == std::vector<double>{0, 1, 1, 1});
    REQUIRE(prob.edge_row(1).limit == 20.0);
    // Travel cost stays separate.
    REQUIRE(prob.edge_costs() == kTinyCosts);

    // 0-1-2-0 uses edge (1, 2): row 0 breaks; 0-1-3-0 does not, and row 1
    // has 1 + 5 + 3 + 2 = 11 <= 20 there.
    const std::vector<double> x_012 = {1, 1, 0, 1, 0, 0};
    const std::vector<double> x_013 = {1, 0, 1, 0, 1, 0};
    const std::vector<double> y_012 = {1, 1, 1, 0};
    const std::vector<double> y_013 = {1, 1, 0, 1};
    REQUIRE_FALSE(prob.satisfies_edge_rows(x_012, y_012));
    REQUIRE(prob.satisfies_edge_rows(x_013, y_013));

    // Without edge rows every route satisfies them.
    cptp::Problem plain;
    plain.build(4, kTinyEdges, kTinyCosts, kTinyProfits, kTinyDemands, 7.0, 0, 0);
    REQUIRE(plain.num_edge_rows() == 0);
    REQUIRE(plain.satisfies_edge_rows(x_012, y_012));
}

TEST_CASE("Edge rows: build rejects bad sizes and negative, NaN or infinite amounts",
          "[edge_rows]") {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> ok_edges(6, 1.0);
    const auto build = [&](cptp::EdgeResourceRow row) {
        cptp::Problem prob;
        prob.build(4, kTinyEdges, kTinyCosts, kTinyProfits, {kTinyDemands}, {7.0}, 0, 0,
                   {std::move(row)});
    };
    REQUIRE_NOTHROW(build({ok_edges, {}, 0.0}));
    REQUIRE_NOTHROW(build({std::vector<double>(6, 0.0), {0, 0, 0, 0}, 1e18}));
    REQUIRE_THROWS_AS(build({std::vector<double>(5, 1.0), {}, 3.0}), std::invalid_argument);
    REQUIRE_THROWS_AS(build({ok_edges, {1, 1, 1}, 3.0}), std::invalid_argument);
    REQUIRE_THROWS_AS(build({{1, 1, -1, 1, 1, 1}, {}, 3.0}), std::invalid_argument);
    REQUIRE_THROWS_AS(build({{1, 1, nan, 1, 1, 1}, {}, 3.0}), std::invalid_argument);
    REQUIRE_THROWS_AS(build({ok_edges, {0, -1, 0, 0}, 3.0}), std::invalid_argument);
    REQUIRE_THROWS_AS(build({ok_edges, {0, nan, 0, 0}, 3.0}), std::invalid_argument);
    // An infinite amount, a natural way to forbid an edge, would be a row
    // HiGHS refuses (#242).
    REQUIRE_THROWS_AS(build({{1, 1, kInf, 1, 1, 1}, {}, 3.0}), std::invalid_argument);
    REQUIRE_THROWS_AS(build({ok_edges, {0, kInf, 0, 0}, 3.0}), std::invalid_argument);
    REQUIRE_NOTHROW(build({ok_edges, {}, kInf}));  // an unlimited row
    REQUIRE_THROWS_AS(build({ok_edges, {}, -1.0}), std::invalid_argument);
    REQUIRE_THROWS_AS(build({ok_edges, {}, nan}), std::invalid_argument);

    // Through the Model, at solve.
    cptp::Model model;
    set_tiny(model);
    model.add_edge_resource(std::vector<double>(5, 1.0), 3.0);
    REQUIRE_THROWS_AS(model.solve({{"output_flag", "false"}}), std::invalid_argument);
}

TEST_CASE("Edge rows: one model row each, an unlimited or empty one left out", "[edge_rows]") {
    const auto num_rows = [](std::vector<cptp::EdgeResourceRow> rows) {
        cptp::Problem prob;
        prob.build(4, kTinyEdges, kTinyCosts, kTinyProfits, {kTinyDemands}, {7.0}, 0, 0,
                   std::move(rows));
        Highs highs;
        highs.setOptionValue("output_flag", false);
        cptp::Logger logger;
        logger.set_enabled(false);
        cptp::HiGHSBridge bridge(prob, highs, logger);
        bridge.build_formulation();
        return highs.getNumRow();
    };
    const int base = num_rows({});
    REQUIRE(num_rows({{kForbid12, {}, 0.0}}) == base + 1);
    REQUIRE(num_rows({{kForbid12, {}, 0.0}, {{1, 1, 1, 1, 1, 1}, {0, 1, 0, 0}, 9.0}}) == base + 2);
    REQUIRE(num_rows({{kForbid12, {}, 1e17}}) == base);
    REQUIRE(num_rows({{std::vector<double>(6, 0.0), {}, 0.0}}) == base);
    // A finite amount HiGHS refuses (>= its large_matrix_value, 1e15) is an
    // error, not a row left out.
    REQUIRE_THROWS_AS(num_rows({{{1, 1, 1e16, 1, 1, 1}, {}, 3.0}}), std::invalid_argument);
}

TEST_CASE("Edge rows: the optimum equals brute force on random graphs", "[edge_rows][model]") {
    int32_t cases = 0;
    int32_t binding = 0;
    for (const bool tour : {true, false}) {
        for (int32_t num_rows = 1; num_rows <= 3; ++num_rows) {
            for (const bool node_amounts : {false, true}) {
                for (const bool zero_cost : {false, true}) {
                    for (uint32_t seed = 0; seed < 4; ++seed) {
                        std::mt19937 rng(seed + (100U * static_cast<uint32_t>(cases)));
                        const int32_t n = 4 + static_cast<int32_t>(rng() % 7);  // 4..10
                        CAPTURE(tour, num_rows, node_amounts, zero_cost, seed, n);
                        ++cases;

                        std::uniform_int_distribution<int> cost(1, 20);
                        std::uniform_int_distribution<int> profit(1, 30);
                        std::uniform_int_distribution<int> demand(0, 5);
                        std::uniform_int_distribution<int> edge_amount(0, 10);
                        std::uniform_int_distribution<int> node_amount(0, 6);
                        std::bernoulli_distribution keep_edge(0.75);
                        std::uniform_real_distribution<double> tightness(0.4, 1.0);

                        std::vector<cptp::Edge> edges;
                        std::vector<double> costs;
                        for (int32_t u = 0; u < n; ++u) {
                            for (int32_t v = u + 1; v < n; ++v) {
                                if (keep_edge(rng)) {
                                    edges.push_back({u, v});
                                    costs.push_back(zero_cost ? 0.0 : cost(rng));
                                }
                            }
                        }
                        std::vector<double> profits(static_cast<size_t>(n), 0.0);
                        std::vector<double> demands(static_cast<size_t>(n), 0.0);
                        double total_demand = 0.0;
                        for (int32_t i = 1; i < n; ++i) {
                            profits[i] = profit(rng);
                            demands[i] = demand(rng);
                            total_demand += demands[i];
                        }
                        const int32_t target = tour ? 0 : n - 1;
                        const double capacity = std::floor(0.7 * total_demand);

                        cptp::Problem relaxed;
                        relaxed.build(n, edges, costs, profits, {demands}, {capacity}, 0, target);
                        const Route free_best = brute_force(relaxed, false);

                        // Limits below the relaxed optimum's use bind it.
                        std::vector<cptp::EdgeResourceRow> rows;
                        for (int32_t r = 0; r < num_rows; ++r) {
                            cptp::EdgeResourceRow row;
                            for (size_t e = 0; e < edges.size(); ++e) {
                                row.edge_amounts.push_back(edge_amount(rng));
                            }
                            row.node_amounts.assign(static_cast<size_t>(n), 0.0);
                            if (node_amounts) {
                                for (auto& a : row.node_amounts) {
                                    a = node_amount(rng);
                                }
                            }
                            const double used = std::isfinite(free_best.objective)
                                                    ? row_activity(row, free_best)
                                                    : 20.0;
                            row.limit = std::floor(tightness(rng) * used);
                            rows.push_back(std::move(row));
                        }

                        cptp::Model model;
                        model.set_graph(n, edges, costs);
                        model.set_source(0);
                        model.set_target(target);
                        model.set_profits(profits);
                        model.add_capacity_resource(demands, capacity);
                        for (const auto& row : rows) {
                            model.add_edge_resource(row.edge_amounts, row.limit, row.node_amounts);
                        }
                        const auto result = model.solve(
                            {{"time_limit", "30"}, {"output_flag", "false"}, {"threads", "1"}});
                        const auto& prob = model.problem();
                        REQUIRE(prob.num_edge_rows() == num_rows);
                        const Route want = brute_force(prob, true);
                        if (std::isfinite(free_best.objective) &&
                            want.objective > free_best.objective + 1e-9) {
                            ++binding;
                        }
                        if (!std::isfinite(want.objective)) {
                            CHECK(result.status == cptp::SolveResult::Status::Infeasible);
                            CHECK_FALSE(result.has_solution());
                            continue;
                        }
                        REQUIRE(result.is_optimal());
                        CHECK_THAT(result.objective, WithinAbs(want.objective, 1e-6));
                        const Route got = result_route(prob, result);
                        for (const auto& row : prob.edge_rows()) {
                            CHECK(row_activity(row, got) <= row.limit + 1e-9);
                        }
                    }
                }
            }
        }
    }
    // The rows changed the optimum in most cases, so the test tests them.
    REQUIRE(binding * 2 > cases);
}

// The construction and local search keep the edge rows (#244): on tiny4 their
// best tour without the row is the optimum 0-1-2-0, which the row forbids;
// with it they find the optimum left, 0-1-3-0. mip_max_nodes 0 stops HiGHS
// before its root LP, so the warm start is all there is.
TEST_CASE("Edge rows: the warm start keeps them", "[edge_rows][model]") {
    cptp::Model model;
    set_tiny(model);
    model.add_edge_resource(kForbid12, 0.0);
    const char* heu_lpg = GENERATE("false", "true");
    INFO("heu_lpg " << heu_lpg);
    const cptp::SolverOptions limited = {{"time_limit", "30"},
                                         {"output_flag", "true"},
                                         {"threads", "1"},
                                         {"mip_max_nodes", "0"},
                                         {"heu_lpg", heu_lpg}};

    std::ostringstream log;
    cptp::SolveResult r;
    {
        struct CoutRedirect {
            std::streambuf* old;
            ~CoutRedirect() { std::cout.rdbuf(old); }
        } redirect{std::cout.rdbuf(log.rdbuf())};
        r = model.solve(limited);
    }
    INFO(log.str());
    REQUIRE(log.str().contains("ub=-1"));  // HiGHS takes the warm start as its incumbent
    REQUIRE(r.nodes == 0);
    REQUIRE(r.has_solution());
    REQUIRE_THAT(r.objective, WithinAbs(-1.0, 1e-6));
    const Route got = result_route(model.problem(), r);
    REQUIRE(row_activity(model.problem().edge_row(0), got) == 0.0);

    // Solved through, the row holds at the optimum.
    const auto full = model.solve(
        {{"time_limit", "30"}, {"output_flag", "false"}, {"threads", "1"}, {"heu_lpg", heu_lpg}});
    REQUIRE(full.is_optimal());
    REQUIRE_THAT(full.objective, WithinAbs(-1.0, 1e-6));
    REQUIRE(full.tour == std::vector<int32_t>{0, 1, 3, 0});
}

// The LP-guided heuristic keeps the edge rows (#244), so the tours it offers
// HiGHS hold them (one that broke a row would throw in tour_to_solution). On
// B-n52-k7-15, a row caps the tour at 8 edges (7 customers): before #244 its
// one tour below HiGHS's incumbent broke the row and was dropped; now it
// offers one that holds it. As in test_model.cpp's #197 test, a weak root
// makes the search branch and a node interval of 1 calls the heuristic before
// every dive; heu_ws false leaves no warm start.
TEST_CASE("Edge rows: the LP-guided heuristic's tours keep them", "[edge_rows][model]") {
    constexpr double kMaxEdges = 8.0;
    cptp::Problem prob = cptp::io::load("benchmarks/instances/spprclib/B-n52-k7-15.sppcc");
    std::vector<cptp::Edge> edges;
    const auto& g = prob.graph();
    for (auto e : g.edges()) {
        edges.push_back({g.edge_source(e), g.edge_target(e)});
    }
    // Copies first: build() replaces the vectors these refer to.
    auto edge_costs = prob.edge_costs();
    auto profits = prob.profits();
    auto demand_rows = prob.demand_rows();
    auto capacities = prob.capacities();
    prob.build(prob.num_nodes(), edges, std::move(edge_costs), std::move(profits),
               std::move(demand_rows), std::move(capacities), prob.source(), prob.target(),
               {{std::vector<double>(edges.size(), 1.0), {}, kMaxEdges}});

    cptp::Model model;
    model.set_problem(std::move(prob));

    std::ostringstream log;
    cptp::SolveResult r;
    {
        struct CoutRedirect {
            std::streambuf* old;
            ~CoutRedirect() { std::cout.rdbuf(old); }
        } redirect{std::cout.rdbuf(log.rdbuf())};
        r = model.solve({{"output_flag", "true"},
                         {"time_limit", "60"},
                         {"threads", "1"},
                         {"random_seed", "0"},
                         {"mip_max_nodes", "300"},
                         {"root_sepa_rounds", "1"},
                         {"heu_lpg_node_interval", "1"},
                         {"heu_ws", "false"}});
    }
    const std::string text = log.str();
    INFO(text);
    const std::regex line(R"(Heuristic:  calls=(\d+) .* solutions=(\d+))");
    std::smatch m;
    REQUIRE(std::regex_search(text, m, line));
    REQUIRE(std::stoll(m[1].str()) > 0);
    REQUIRE(std::stoll(m[2].str()) > 0);

    // What HiGHS reports holds the row (the edges traversed).
    REQUIRE(r.has_solution());
    REQUIRE(static_cast<double>(r.tour.size() - 1) <= kMaxEdges);
}

// extract_result reports a warm start HiGHS never took only if it satisfies
// HiGHS's rows (#195, #242), the edge rows among them. With no callbacks HiGHS
// never sees the warm start.
TEST_CASE("HiGHSBridge: a warm start that breaks an edge row is not reported", "[edge_rows]") {
    const bool forbid = GENERATE(false, true);
    INFO("edge (1, 2) forbidden: " << forbid);
    std::vector<cptp::EdgeResourceRow> rows;
    if (forbid) {
        rows.push_back({kForbid12, {}, 0.0});
    }
    cptp::Problem prob;
    prob.build(4, kTinyEdges, kTinyCosts, kTinyProfits, {kTinyDemands}, {7.0}, 0, 0, rows);

    Highs highs;
    highs.setOptionValue("output_flag", false);
    highs.setOptionValue("presolve", "off");
    highs.setOptionValue("threads", 1);
    highs.setOptionValue("mip_max_nodes", 0);
    cptp::Logger logger;
    logger.set_enabled(false);
    cptp::HiGHSBridge bridge(prob, highs, logger);
    bridge.build_formulation();

    // Tour 0-1-2-0 over edges 0, 1 and 3.
    const auto m = static_cast<size_t>(kTinyEdges.size());
    std::vector<double> start(m + 4, 0.0);
    for (const size_t e : {0U, 1U, 3U}) {
        start[e] = 1.0;
    }
    for (const size_t i : {0U, 1U, 2U}) {
        start[m + i] = 1.0;
    }
    bridge.complete_solution(start);
    REQUIRE(prob.satisfies_edge_rows(std::span<const double>(start).subspan(0, m),
                                     std::span<const double>(start).subspan(m, 4)) == !forbid);
    bridge.set_warm_start_solution(start);

    REQUIRE(highs.run() == HighsStatus::kWarning);  // the node limit
    const auto r = bridge.extract_result();
    REQUIRE(r.nodes == 0);
    REQUIRE(r.has_solution() == !forbid);
    if (!forbid) {
        REQUIRE_THAT(r.objective, WithinAbs(-11.0, 1e-6));
    }
}

TEST_CASE("Edge rows: an unlimited row changes nothing", "[edge_rows][model]") {
    const cptp::SolverOptions options = {
        {"time_limit", "30"}, {"output_flag", "false"}, {"threads", "1"}};
    cptp::Model plain;
    set_tiny(plain);
    const auto want = plain.solve(options);
    cptp::Model model;
    set_tiny(model);
    model.add_edge_resource(std::vector<double>(6, 1.0), 1e18, std::vector<double>(4, 1.0));
    const auto got = model.solve(options);
    REQUIRE(want.is_optimal());
    REQUIRE(got.is_optimal());
    REQUIRE(got.objective == want.objective);
    REQUIRE(got.tour == want.tour);
    REQUIRE(got.nodes == want.nodes);
}
