// Ng-path labeling bounds at the root (#251) and in reduced-cost fixing (#252),
// against every elementary route of small graphs and against the walk labeling
// they replace.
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
#include <iterator>
#include <latch>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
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
size_t require_valid(const cptp::Problem& prob, const pre::NgBounds& ng) {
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

// Costs of one round of reduced-cost fixing.
struct RoundCosts {
    std::vector<double> edges;
    std::vector<double> profits;
};

// Of either sign, so that many edges and 2-cycles are negative.
RoundCosts random_costs(std::mt19937& rng, const cptp::Problem& prob) {
    std::uniform_real_distribution<double> cost(-15.0, 20.0);
    std::uniform_real_distribution<double> profit(-15.0, 20.0);
    RoundCosts out{.edges = std::vector<double>(static_cast<size_t>(prob.num_edges())),
                   .profits = std::vector<double>(static_cast<size_t>(prob.num_nodes()))};
    std::ranges::generate(out.edges, [&] { return cost(rng); });
    std::ranges::generate(out.profits, [&] { return profit(rng); });
    return out;
}

// `prob` with other costs, its edges numbered alike.
cptp::Problem with_costs(const cptp::Problem& prob, const RoundCosts& costs) {
    std::vector<cptp::Edge> edges;
    for (const auto e : prob.graph().edges()) {
        edges.push_back({prob.graph().edge_source(e), prob.graph().edge_target(e)});
    }
    cptp::Problem out;
    out.build(prob.num_nodes(), edges, costs.edges, costs.profits, prob.demand_rows(),
              prob.capacities(), prob.source(), prob.target());
    return out;
}

bool same_fronts(const pre::LabelFronts& a, const pre::LabelFronts& b) {
    return std::ranges::equal(a, b, [](const auto& x, const auto& y) {
        return std::ranges::equal(x, y, [](const pre::Label& l, const pre::Label& k) {
            return l.cost == k.cost && l.demand == k.demand;
        });
    });
}

// The same to the last bit.
bool same_bounds(const pre::NgBounds& a, const pre::NgBounds& b) {
    return a.f == b.f && a.b == b.b && a.edge_lb == b.edge_lb && a.timed_out == b.timed_out &&
           same_fronts(a.front_f, b.front_f) && same_fronts(a.front_b, b.front_b);
}

// Profits that follow the demands of row 0, so that much of it is a knapsack
// and, with kBranch, the solve has to branch: fixing in the tree only starts
// there. The source has edges to three customers alone, the first the
// cheapest, so that routes without that one cost clearly more: the bound that
// fixing a node to 1 goes by.
cptp::Problem branching_problem(std::mt19937& rng, int32_t rows, bool tour) {
    constexpr int32_t kNodes = 11;
    std::uniform_int_distribution<int> cost(1, 12);
    std::uniform_int_distribution<int> dem(10, 30);
    std::uniform_int_distribution<int> extra(4, 8);
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int32_t u = 0; u < kNodes; ++u) {
        for (int32_t v = u + 1; v < kNodes; ++v) {
            if (u == 0 && v > 3) {
                continue;
            }
            edges.push_back({u, v});
            costs.push_back(u > 0 ? cost(rng) : 4 + extra(rng));
        }
    }
    costs[0] = 1.0;  // {0, 1}
    std::vector<std::vector<double>> demands(static_cast<size_t>(rows),
                                             std::vector<double>(kNodes, 0.0));
    std::vector<double> profits(kNodes, 0.0);
    for (size_t v = 1; v + (tour ? 0 : 1) < kNodes; ++v) {
        for (auto& row : demands) {
            row[v] = dem(rng);
        }
        profits[v] = demands[0][v] + extra(rng);
    }
    cptp::Problem prob;
    prob.build(kNodes, edges, costs, profits, demands,
               std::vector<double>(static_cast<size_t>(rows), 85.0), 0, tour ? 0 : kNodes - 1);
    return prob;
}

// Leaves the gap to the tree and the edges to reduced-cost fixing.
const cptp::SolverOptions kBranch = {
    {"enable_rci", "false"},
    {"enable_multistar", "false"},
    {"edge_elimination", "false"},
    {"bounds_propagation", "false"},
};

double best_cost(const cptp::Problem& prob) {
    double best = kInf;
    for (const Route& r : all_routes(prob)) {
        best = std::min(best, r.cost);
    }
    return best;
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

TEST_CASE("Ng labeling: a reused object's rounds are valid and a new one's (#252)",
          "[labeling][ng][rc_fixing]") {
    std::mt19937 rng(252);
    size_t routes = 0;
    for (int trial = 0; trial < 12; ++trial) {
        for (const bool tour : {true, false}) {
            for (int32_t rows = 1; rows <= 3; ++rows) {
                const Shape shape{.nodes = 6 + (trial % 2),
                                  .rows = rows,
                                  .tour = tour,
                                  .density = trial % 3 == 0 ? 0.6 : 1.0,
                                  .scale = trial % 4 == 3 ? 0.1 : 1.0,
                                  .least_demand = trial % 2,
                                  .capacity = 6.0 + (2.0 * (trial % 4))};
                const auto prob = random_problem(rng, shape);
                pre::NgLabeling reused(prob);
                for (int round = 0; round < 10; ++round) {
                    INFO("trial " << trial << " tour " << tour << " rows " << rows << " round "
                                  << round);
                    const auto costs = random_costs(rng, prob);
                    const auto ng = reused.bounds(costs.edges, costs.profits);
                    routes += require_valid(with_costs(prob, costs), ng);
                    REQUIRE(
                        same_bounds(ng, pre::NgLabeling(prob).bounds(costs.edges, costs.profits)));
                }
                // Back at the problem's own costs, as if nothing had been between.
                REQUIRE(
                    same_bounds(reused.bounds(prob.edge_costs(), prob.profits()),
                                pre::NgLabeling(prob).bounds(prob.edge_costs(), prob.profits())));
            }
        }
    }
    REQUIRE(routes > 0);
}

TEST_CASE("Ng labeling: a stopped round has no bounds and leaves no trace (#252)",
          "[labeling][ng][rc_fixing]") {
    std::mt19937 rng(2520);
    const auto past = std::chrono::steady_clock::now() - std::chrono::seconds(1);
    int completed = 0;
    int stopped = 0;
    for (int trial = 0; trial < 6; ++trial) {
        for (const bool tour : {true, false}) {
            const auto prob = random_problem(rng, {.tour = tour, .least_demand = trial % 2});
            pre::NgLabeling reused(prob);
            // From the first extensions on to a round that runs to its end.
            for (const int64_t budget : {1, 2, 5, 10, 20, 50, 100, 100000}) {
                INFO("trial " << trial << " tour " << tour << " budget " << budget);
                const auto cut = random_costs(rng, prob);
                const auto spent = reused.bounds(cut.edges, cut.profits, budget);
                REQUIRE_FALSE(spent.timed_out);
                if (spent.empty()) {
                    ++stopped;
                    REQUIRE(spent.edge_lb.empty());
                } else {
                    ++completed;
                    REQUIRE(
                        same_bounds(spent, pre::NgLabeling(prob).bounds(cut.edges, cut.profits)));
                }

                const auto next = random_costs(rng, prob);
                const auto want = pre::NgLabeling(prob).bounds(next.edges, next.profits);
                REQUIRE_FALSE(want.empty());
                REQUIRE(same_bounds(reused.bounds(next.edges, next.profits), want));

                const auto late = reused.bounds(cut.edges, cut.profits, 0, past);
                REQUIRE(late.empty());
                REQUIRE(late.edge_lb.empty());
                REQUIRE(late.timed_out);
                REQUIRE(same_bounds(reused.bounds(next.edges, next.profits), want));
            }
        }
    }
    REQUIRE(stopped >= 12);
    REQUIRE(completed >= 12);
}

TEST_CASE("Ng labeling: a node priced out leaves the best route without it (#252)",
          "[labeling][ng][rc_fixing]") {
    // What fixing to 1 asks for: up to 8 customers beside each one, so under
    // one row the bound is that route's own cost.
    std::mt19937 rng(2521);
    for (int trial = 0; trial < 10; ++trial) {
        for (const bool tour : {true, false}) {
            const auto prob = random_problem(rng, {.tour = tour, .least_demand = trial % 2});
            const auto costs = random_costs(rng, prob);
            const auto routes = all_routes(with_costs(prob, costs));
            pre::NgLabeling reused(prob);
            for (int32_t v = 1; v < prob.num_nodes(); ++v) {
                if (v == prob.target()) {
                    continue;
                }
                INFO("trial " << trial << " tour " << tour << " without " << v);
                double want = kInf;
                for (const Route& r : routes) {
                    if (std::ranges::find(r.nodes, v) == r.nodes.end()) {
                        want = std::min(want, r.cost);
                    }
                }
                REQUIRE(want < kInf);
                auto profits = costs.profits;
                profits[static_cast<size_t>(v)] = -1e30;
                const auto ng = reused.bounds(costs.edges, profits);
                REQUIRE_FALSE(ng.empty());
                REQUIRE_THAT(std::ranges::min(ng.edge_lb), WithinAbs(want, kTol));
            }
        }
    }
}

TEST_CASE("Ng labeling: zero-demand cycles under a round's costs (#252)",
          "[labeling][ng][rc_fixing]") {
    // Too many for an ng-set: bounds in the rounds without a negative cycle.
    const auto large = weightless_line(80);
    const std::vector<double> nothing(81, 0.0);
    pre::NgLabeling reused(large);
    for (int round = 0; round < 3; ++round) {
        INFO("round " << round);
        const auto none = reused.bounds(large.edge_costs(), large.profits());
        REQUIRE(none.empty());
        REQUIRE_FALSE(none.timed_out);
        const auto ng = reused.bounds(large.edge_costs(), nothing);
        REQUIRE_FALSE(ng.empty());
        // One customer and back, or the whole line round.
        REQUIRE_THAT(std::ranges::min(ng.edge_lb), WithinAbs(10.0, kTol));
        require_valid(with_costs(large, {.edges = large.edge_costs(), .profits = nothing}), ng);
    }

    // The ng-sets hold a component that fits though the problem's own costs
    // give it no negative cycle.
    const auto worth = weightless_line(12);
    const auto small =
        with_costs(worth, {.edges = worth.edge_costs(), .profits = std::vector<double>(13, 0.0)});
    pre::NgLabeling other(small);
    require_valid(small, other.bounds(small.edge_costs(), small.profits()));
    const auto ng = other.bounds(small.edge_costs(), worth.profits());
    require_valid(worth, ng);
    for (const double lb : ng.edge_lb) {
        REQUIRE_THAT(lb, WithinAbs(10.0 + 11.0 - 120.0, kTol));
    }
}

TEST_CASE("Ng labeling: calls at once each have their own object (#252)",
          "[labeling][ng][rc_fixing][parallel]") {
    constexpr int kThreads = 4;
    constexpr int kRounds = 40;
    std::mt19937 rng(2522);
    for (const bool tour : {true, false}) {
        INFO("tour " << tour);
        const auto prob = random_problem(rng, {.nodes = 9, .tour = tour});
        std::vector<RoundCosts> costs;
        std::vector<pre::NgBounds> want;
        for (int i = 0; i < kThreads * kRounds; ++i) {
            costs.push_back(random_costs(rng, prob));
            want.push_back(pre::NgLabeling(prob).bounds(costs.back().edges, costs.back().profits));
        }

        pre::NgLabelingPool pool(prob);
        for (int i = 0; i < 3; ++i) {
            REQUIRE(same_bounds(pool.bounds(costs[0].edges, costs[0].profits), want[0]));
            REQUIRE(pool.idle() == 1);
        }

        // Catch2's assertions are not thread-safe: check after the threads.
        std::vector<char> same(costs.size(), 0);
        std::latch start(kThreads);
        {
            std::vector<std::jthread> threads;
            threads.reserve(kThreads);
            for (int t = 0; t < kThreads; ++t) {
                threads.emplace_back([&, t] {
                    start.arrive_and_wait();
                    for (int i = t; i < kThreads * kRounds; i += kThreads) {
                        const auto at = static_cast<size_t>(i);
                        // Every third one is stopped first, on whichever object it gets.
                        if (i % 3 == 0) {
                            (void)pool.bounds(costs[at].edges, costs[at].profits, 1);
                        }
                        same[at] = static_cast<char>(
                            same_bounds(pool.bounds(costs[at].edges, costs[at].profits), want[at]));
                    }
                });
            }
        }
        REQUIRE(std::ranges::count(same, 1) == std::ssize(same));
        REQUIRE(pool.idle() >= 1);
        REQUIRE(pool.idle() <= kThreads);
    }
}

TEST_CASE("Reduced-cost fixing with ng-paths keeps the optimum (#252)", "[model][ng][rc_fixing]") {
    std::mt19937 rng(2523);
    const std::vector<cptp::SolverOptions> strategies = {
        {{"rc_fixing", "adaptive"}},
        {{"rc_fixing", "on_ub_improvement"}},
        {{"rc_fixing", "periodic"}, {"rc_fixing_interval", "1"}},
    };
    int64_t to_zero = 0;
    for (int trial = 0; trial < 6; ++trial) {
        for (const bool tour : {true, false}) {
            for (const int32_t rows : {1, 3}) {
                const auto prob = branching_problem(rng, rows, tour);
                const double best = best_cost(prob);
                REQUIRE(best < kInf);
                for (const auto& strategy : strategies) {
                    for (const char* fix_to_one : {"false", "true"}) {
                        INFO("trial " << trial << " tour " << tour << " rows " << rows << " "
                                      << strategy.front().second << " to one " << fix_to_one);
                        cptp::Model model;
                        model.set_problem(prob);
                        auto opts = kQuiet;
                        opts.insert(opts.end(), strategy.begin(), strategy.end());
                        opts.emplace_back("rc_fixing_labeling", "ng");
                        opts.emplace_back("rc_fixing_to_one", fix_to_one);
                        opts.insert(opts.end(), kBranch.begin(), kBranch.end());
                        // Fixing to 1 is tried under the smaller gap the cuts leave.
                        opts.emplace_back("enable_rci", fix_to_one);
                        opts.emplace_back("enable_multistar", fix_to_one);
                        const auto result = model.solve(opts);
                        REQUIRE(result.is_optimal());
                        REQUIRE_THAT(result.objective, WithinAbs(best, 1e-6));
                        to_zero += result.rc_fix0_count;
                    }
                }
            }
        }
    }
    // No node is fixed to 1 on these graphs, so that is not required; the bound
    // for it is tested by itself above, on a node priced out.
    REQUIRE(to_zero > 0);

    cptp::Model model;
    model.set_problem(random_problem(rng, {}));
    auto opts = kQuiet;
    opts.emplace_back("rc_fixing_labeling", "paths");
    REQUIRE_THROWS_AS(model.solve(opts), std::invalid_argument);
}

TEST_CASE("Reduced-cost fixing with ng-paths in a parallel tree search: small graphs (#252)",
          "[model][ng][rc_fixing][parallel][procs4]") {
    std::mt19937 rng(2524);
    int64_t fixed = 0;
    for (int trial = 0; trial < 6; ++trial) {
        for (const bool tour : {true, false}) {
            const int32_t rows = 1 + (trial % 3);
            INFO("trial " << trial << " tour " << tour << " rows " << rows);
            const auto prob = branching_problem(rng, rows, tour);
            cptp::Model model;
            model.set_problem(prob);
            auto opts = kQuiet;
            const cptp::SolverOptions more = {
                {"parallel", "on"},           {"threads", "4"},
                {"rc_fixing", "periodic"},    {"rc_fixing_interval", "1"},
                {"rc_fixing_to_one", "true"}, {"rc_fixing_labeling", "ng"}};
            opts.insert(opts.end(), more.begin(), more.end());
            opts.insert(opts.end(), kBranch.begin(), kBranch.end());
            const auto result = model.solve(opts);
            REQUIRE(result.is_optimal());
            REQUIRE_THAT(result.objective, WithinAbs(best_cost(prob), 1e-6));
            fixed += result.rc_fix0_count + result.rc_fix1_count;
        }
    }
    REQUIRE(fixed > 0);
}

TEST_CASE("Reduced-cost fixing with ng-paths in a parallel tree search: B-n45-k6-54 (#252)",
          "[model][ng][rc_fixing][parallel][slow][procs4]") {
    cptp::Model model;
    model.set_problem(cptp::io::load("benchmarks/instances/spprclib/B-n45-k6-54.sppcc"));
    const auto result = model.solve({{"output_flag", "false"},
                                     {"time_limit", "120"},
                                     {"parallel", "on"},
                                     {"threads", "4"},
                                     {"rc_fixing", "periodic"},
                                     {"rc_fixing_interval", "5"},
                                     {"rc_fixing_labeling", "ng"}});
    REQUIRE(result.is_optimal());
    REQUIRE_THAT(result.objective, WithinAbs(-74278.0, 1.0));
    REQUIRE(result.rc_fix0_count > 0);
}
