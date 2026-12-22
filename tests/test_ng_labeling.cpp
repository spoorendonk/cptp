// Ng-path labeling bounds at the root (#251), against every elementary route of
// small graphs and against the walk labeling they replace.
#include "core/io.h"
#include "core/problem.h"
#include "model/model.h"
#include "preprocess/edge_elimination.h"
#include "preprocess/ng_labeling.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <chrono>
#include <cstdint>
#include <functional>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Catch::Matchers::WithinAbs;

namespace {

namespace pre = cptp::preprocess;

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kTol = 1e-7;

const cptp::SolverOptions kQuiet = {
    {"time_limit", "30"},
    {"output_flag", "false"},
};

double correction(const cptp::Problem& prob) {
    return prob.is_tour() ? prob.profit(prob.source()) : 0.0;
}

// A tour or s-t path: its nodes in order (a tour's depot only first), its
// edges, and its objective.
struct Route {
    std::vector<int32_t> nodes;
    std::vector<int32_t> edges;
    double cost = 0.0;
};

// Every elementary tour (one customer: the depot edge twice) or s-t path that
// satisfies all capacity rows.
std::vector<Route> all_routes(const cptp::Problem& prob) {
    const auto& graph = prob.graph();
    const auto rows = static_cast<size_t>(prob.num_capacities());
    std::vector<Route> out;
    std::vector<char> on(static_cast<size_t>(prob.num_nodes()), 0);
    std::vector<double> load(rows, 0.0);
    Route route;
    auto fits = [&] {
        for (size_t k = 0; k < rows; ++k) {
            const double cap = prob.capacity(static_cast<int32_t>(k));
            if (load[k] > cap + (1e-12 * std::max(1.0, cap))) {
                return false;
            }
        }
        return true;
    };
    std::function<void(int32_t)> visit = [&](int32_t u) {
        const auto before = load;
        for (size_t k = 0; k < rows; ++k) {
            load[k] += prob.demand(static_cast<int32_t>(k), u);
        }
        on[static_cast<size_t>(u)] = 1;
        route.nodes.push_back(u);
        route.cost -= prob.profit(u);
        if (fits()) {
            if (!prob.is_tour() && u == prob.target()) {
                out.push_back(route);
            } else {
                for (const auto e : graph.incident_edges(u)) {
                    const int32_t v = graph.other_endpoint(e, u);
                    const bool closes = prob.is_tour() && v == prob.source();
                    if (on[static_cast<size_t>(v)] != 0 && !closes) {
                        continue;
                    }
                    route.edges.push_back(e);
                    route.cost += prob.edge_cost(e);
                    if (closes) {
                        out.push_back(route);
                    } else {
                        visit(v);
                    }
                    route.cost -= prob.edge_cost(e);
                    route.edges.pop_back();
                }
            }
        }
        route.cost += prob.profit(u);
        route.nodes.pop_back();
        on[static_cast<size_t>(u)] = 0;
        load = before;
    };
    visit(prob.source());
    return out;
}

// `front` has a label that costs no more than `cost` and loads no more than `load`.
bool covered(const std::vector<pre::Label>& front, double cost, double load, double load_tol) {
    return std::ranges::any_of(front, [&](const pre::Label& l) {
        return l.cost <= cost + kTol && l.demand <= load + load_tol;
    });
}

// The nodes all of whose edges are eliminated.
std::vector<char> eliminated_nodes(const cptp::Problem& prob, const std::vector<bool>& edges) {
    std::vector<char> out(static_cast<size_t>(prob.num_nodes()), 1);
    for (const auto e : prob.graph().edges()) {
        if (!edges[static_cast<size_t>(e)]) {
            out[static_cast<size_t>(prob.graph().edge_source(e))] = 0;
            out[static_cast<size_t>(prob.graph().edge_target(e))] = 0;
        }
    }
    return out;
}

// No bound of `ng` is above the best route it stands for, and nothing of an
// optimal route is eliminated at UB = optimum. Returns the number of routes.
size_t require_valid(const cptp::Problem& prob, const pre::NgRootBounds& ng) {
    const auto n = static_cast<size_t>(prob.num_nodes());
    const auto m = static_cast<size_t>(prob.num_edges());
    REQUIRE(ng.f.size() == n);
    REQUIRE(ng.b.size() == n);
    REQUIRE(ng.front_f.size() == n);
    REQUIRE(ng.front_b.size() == n);
    REQUIRE(ng.edge_lb.size() == m);
    REQUIRE_FALSE(ng.timed_out);

    const auto routes = all_routes(prob);
    const double corr = correction(prob);
    const double load_tol = 1e-12 + (2e-9 * std::max(1.0, std::min(prob.capacity(), 1e3)));
    std::vector<double> best_edge(m, kInf);
    std::vector<double> best_node(n, kInf);
    double best = kInf;
    bool prefixes_covered = true;
    bool suffixes_covered = true;
    for (const Route& r : routes) {
        best = std::min(best, r.cost);
        for (const int32_t e : r.edges) {
            auto& x = best_edge[static_cast<size_t>(e)];
            x = std::min(x, r.cost);
        }
        for (const int32_t v : r.nodes) {
            auto& x = best_node[static_cast<size_t>(v)];
            x = std::min(x, r.cost);
        }
        // The part up to each node, and the part from it on, both with it.
        double cost = 0.0;
        double load = 0.0;
        double total = 0.0;
        for (const int32_t v : r.nodes) {
            total += prob.demand(v);
        }
        for (size_t i = 0; i < r.nodes.size(); ++i) {
            const int32_t v = r.nodes[i];
            const auto vi = static_cast<size_t>(v);
            cost += (i > 0 ? prob.edge_cost(r.edges[i - 1]) : 0.0) - prob.profit(v);
            load += prob.demand(v);
            prefixes_covered = prefixes_covered && ng.f[vi] <= cost + kTol &&
                               covered(ng.front_f[vi], cost, load, load_tol);
            if (prob.is_tour() && i == 0) {
                continue;  // from the depot on: the whole tour, not a part
            }
            const double rest = r.cost - cost - prob.profit(v) - corr;
            const double rest_load =
                total - load + prob.demand(v) + (prob.is_tour() ? prob.demand(prob.source()) : 0.0);
            suffixes_covered = suffixes_covered && ng.b[vi] <= rest + kTol &&
                               covered(ng.front_b[vi], rest, rest_load, load_tol);
        }
    }
    REQUIRE(prefixes_covered);
    REQUIRE(suffixes_covered);

    const auto joined = pre::edge_lower_bounds(prob, ng.f, ng.b, corr, &ng.front_f, &ng.front_b);
    for (size_t e = 0; e < m; ++e) {
        INFO("edge " << e);
        REQUIRE(ng.edge_lb[e] <= best_edge[e] + kTol);
        REQUIRE(joined[e] <= best_edge[e] + kTol);
        // Its own path's halves are among the labels, so it is no weaker.
        REQUIRE(ng.edge_lb[e] >= joined[e] - kTol);
    }
    for (size_t v = 0; v < n; ++v) {
        if (prob.is_tour() && static_cast<int32_t>(v) == prob.source()) {
            continue;  // f and b are the depot alone there, not a way through it
        }
        INFO("node " << v);
        const double through = ng.f[v] + ng.b[v] + prob.profit(static_cast<int32_t>(v)) + corr;
        REQUIRE(through <= best_node[v] + kTol);
    }
    if (routes.empty()) {
        return 0;
    }

    const auto by_edge = pre::edge_elimination(prob, ng.edge_lb, best);
    const auto by_node = pre::edge_elimination(prob, ng.f, ng.b, best, corr);
    const auto gone = eliminated_nodes(prob, by_edge);
    for (const Route& r : routes) {
        if (r.cost > best + 1e-9) {
            continue;
        }
        for (const int32_t e : r.edges) {
            INFO("edge " << e << " of an optimal route");
            REQUIRE_FALSE(by_edge[static_cast<size_t>(e)]);
            REQUIRE_FALSE(by_node[static_cast<size_t>(e)]);
        }
        for (const int32_t v : r.nodes) {
            INFO("node " << v << " of an optimal route");
            REQUIRE(gone[static_cast<size_t>(v)] == 0);
        }
    }
    return routes.size();
}

struct Shape {
    int32_t nodes = 7;
    int32_t rows = 1;
    bool tour = true;
    double density = 1.0;  // chance that an edge is there
    double scale = 1.0;    // of the demands and capacities
    int32_t least_demand = 1;
    double capacity = 12.0;  // of every row, times scale
};

cptp::Problem random_problem(std::mt19937& rng, const Shape& shape) {
    std::uniform_int_distribution<int> cost(1, 20);
    std::uniform_int_distribution<int> profit(0, 30);
    std::uniform_int_distribution<int> dem(shape.least_demand, 4);
    std::uniform_real_distribution<double> coin(0.0, 1.0);
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int32_t u = 0; u < shape.nodes; ++u) {
        for (int32_t v = u + 1; v < shape.nodes; ++v) {
            if (coin(rng) < shape.density) {
                edges.push_back({u, v});
                costs.push_back(cost(rng));
            }
        }
    }
    const auto n = static_cast<size_t>(shape.nodes);
    std::vector<double> profits(n);
    for (auto& p : profits) {
        p = profit(rng);
    }
    std::vector<std::vector<double>> demands(static_cast<size_t>(shape.rows),
                                             std::vector<double>(n));
    for (auto& row : demands) {
        for (auto& d : row) {
            d = dem(rng) * shape.scale;
        }
    }
    cptp::Problem prob;
    prob.build(shape.nodes, edges, costs, profits, demands,
               std::vector<double>(static_cast<size_t>(shape.rows), shape.capacity * shape.scale),
               0, shape.tour ? 0 : shape.nodes - 1);
    return prob;
}

// Zero-demand customers 1..k in a line of edges that cost 1, each worth 10, so
// that going back and forth between two pays; depot 0 at both ends.
cptp::Problem weightless_line(int32_t k) {
    std::vector<cptp::Edge> edges = {{0, 1}, {0, k}};
    std::vector<double> costs = {5.0, 5.0};
    for (int32_t v = 1; v < k; ++v) {
        edges.push_back({v, v + 1});
        costs.push_back(1.0);
    }
    std::vector<double> profits(static_cast<size_t>(k) + 1, 10.0);
    profits[0] = 0.0;
    cptp::Problem prob;
    prob.build(k + 1, edges, costs, profits, std::vector<double>(static_cast<size_t>(k) + 1, 0.0),
               5.0, 0, 0);
    return prob;
}

}  // namespace

TEST_CASE("Ng labeling: bounds hold for every route of small graphs (#251)", "[labeling][ng]") {
    std::mt19937 rng(251);
    size_t routes = 0;
    for (int trial = 0; trial < 40; ++trial) {
        for (const bool tour : {true, false}) {
            for (int32_t rows = 1; rows <= 3; ++rows) {
                const Shape shape{.nodes = 6 + (trial % 3),
                                  .rows = rows,
                                  .tour = tour,
                                  .density = trial % 2 == 0 ? 1.0 : 0.6,
                                  .capacity = 6.0 + (2.0 * (trial % 5))};
                INFO("trial " << trial << " tour " << tour << " rows " << rows);
                const auto prob = random_problem(rng, shape);
                routes += require_valid(prob, pre::ng_root_bounds(prob));
            }
        }
    }
    REQUIRE(routes > 0);
}

TEST_CASE("Ng labeling: exact when the ng-sets hold every customer (#251)", "[labeling][ng]") {
    // Up to 8 customers beside each one, so an ng-path is elementary, and
    // under one row the bound is the optimum through the edge.
    std::mt19937 rng(2510);
    for (int trial = 0; trial < 40; ++trial) {
        for (const bool tour : {true, false}) {
            INFO("trial " << trial << " tour " << tour);
            const auto prob = random_problem(rng, {.tour = tour});
            const auto ng = pre::ng_root_bounds(prob);
            std::vector<double> want(static_cast<size_t>(prob.num_edges()), kInf);
            for (const Route& r : all_routes(prob)) {
                for (const int32_t e : r.edges) {
                    auto& x = want[static_cast<size_t>(e)];
                    x = std::min(x, r.cost);
                }
            }
            for (size_t e = 0; e < want.size(); ++e) {
                INFO("edge " << e);
                if (want[e] >= kInf) {
                    REQUIRE(ng.edge_lb[e] >= kInf);
                } else {
                    REQUIRE_THAT(ng.edge_lb[e], WithinAbs(want[e], kTol));
                }
            }
        }
    }
}

TEST_CASE("Ng labeling: fractional, zero and extreme capacities (#251)", "[labeling][ng]") {
    std::mt19937 rng(2511);
    const std::vector<std::pair<std::string, Shape>> shapes = {
        {"tenths, routes at exactly Q", {.scale = 0.1}},
        {"tiny", {.scale = 1e-3 / 12.0}},
        {"Q = 0", {.least_demand = 0, .capacity = 0.0}},
        {"huge", {.capacity = 1e18}},
        {"infinite", {.capacity = kInf}},
        {"no demand", {.scale = 0.0, .capacity = 1.0}},
        {"zero demands among others", {.least_demand = 0}},
    };
    for (const auto& [name, base] : shapes) {
        size_t routes = 0;
        for (int trial = 0; trial < 20; ++trial) {
            for (const bool tour : {true, false}) {
                Shape shape = base;
                shape.tour = tour;
                INFO(name << " trial " << trial << " tour " << tour);
                const auto prob = random_problem(rng, shape);
                routes += require_valid(prob, pre::ng_root_bounds(prob));
            }
        }
        INFO(name);
        REQUIRE(routes > 0);
    }
}

TEST_CASE("Ng labeling: zero-demand negative cycles (#251)", "[labeling][ng]") {
    // The walk labeling gives up on these; the ng one takes in what fits in
    // an ng-set, wider than kNgNeighbors here, and gives up beyond.
    const auto small = weightless_line(12);
    REQUIRE(pre::labeling_from(small, 0).empty());
    const auto ng = pre::ng_root_bounds(small);
    require_valid(small, ng);
    for (const double lb : ng.edge_lb) {
        REQUIRE_THAT(lb, WithinAbs(10.0 + 11.0 - 120.0, kTol));  // all 12, once round
    }

    const auto large = pre::ng_root_bounds(weightless_line(80));
    REQUIRE(large.empty());
    REQUIRE_FALSE(large.timed_out);
}

TEST_CASE("Ng labeling: stops at its budget and its deadline (#251)", "[labeling][ng]") {
    std::mt19937 rng(2512);
    const auto prob = random_problem(rng, {});
    const auto late =
        pre::ng_root_bounds(prob, 0, std::chrono::steady_clock::now() - std::chrono::seconds(1));
    REQUIRE(late.empty());
    REQUIRE(late.edge_lb.empty());
    REQUIRE(late.timed_out);

    const auto spent = pre::ng_root_bounds(prob, 1);
    REQUIRE(spent.empty());
    REQUIRE(spent.edge_lb.empty());
    REQUIRE_FALSE(spent.timed_out);
}

TEST_CASE("Ng labeling: no weaker than the walk labeling (#251)", "[labeling][ng]") {
    for (const char* path : {"tests/data/tiny4.txt", "tests/data/tiny4_path.txt",
                             "benchmarks/instances/spprclib/B-n45-k6-54.sppcc"}) {
        INFO(path);
        const auto prob = cptp::io::load(path);
        const auto ng = pre::ng_root_bounds(prob);
        REQUIRE_FALSE(ng.empty());
        pre::LabelFronts ff;
        pre::LabelFronts fb;
        const auto f = pre::labeling_from(prob, prob.source(), 0, pre::LabelRows::kFirst, -1,
                                          nullptr, pre::kNoLabelingDeadline, false, &ff);
        const auto b = pre::labeling_from(prob, prob.target(), 0, pre::LabelRows::kFirst, -1,
                                          nullptr, pre::kNoLabelingDeadline, false, &fb);
        const auto walk = pre::edge_lower_bounds(prob, f, b, correction(prob), &ff, &fb);
        for (size_t v = 0; v < f.size(); ++v) {
            INFO("node " << v);
            REQUIRE(ng.f[v] >= f[v] - kTol);
            REQUIRE(ng.b[v] >= b[v] - kTol);
        }
        for (size_t e = 0; e < walk.size(); ++e) {
            INFO("edge " << e);
            REQUIRE(ng.edge_lb[e] >= walk[e] - kTol);
        }
    }
}

TEST_CASE("Ng labeling: labeling_root keeps the optimum (#251)", "[model][ng]") {
    std::mt19937 rng(2513);
    for (int trial = 0; trial < 4; ++trial) {
        for (const bool tour : {true, false}) {
            for (const int32_t rows : {1, 3}) {
                const auto prob = random_problem(rng, {.rows = rows, .tour = tour});
                double best = kInf;
                for (const Route& r : all_routes(prob)) {
                    best = std::min(best, r.cost);
                }
                REQUIRE(best < kInf);
                for (const char* root : {"walk", "ng"}) {
                    for (const char* all_pairs : {"false", "true"}) {
                        INFO("trial " << trial << " tour " << tour << " rows " << rows << " root "
                                      << root << " all pairs " << all_pairs);
                        cptp::Model model;
                        model.set_problem(prob);
                        auto opts = kQuiet;
                        opts.emplace_back("labeling_root", root);
                        opts.emplace_back("all_pairs_bounds", all_pairs);
                        const auto result = model.solve(opts);
                        REQUIRE(result.is_optimal());
                        REQUIRE_THAT(result.objective, WithinAbs(best, 1e-6));
                    }
                }
            }
        }
    }
    cptp::Model model;
    model.set_problem(random_problem(rng, {}));
    auto opts = kQuiet;
    opts.emplace_back("labeling_root", "paths");
    REQUIRE_THROWS_AS(model.solve(opts), std::invalid_argument);
}
