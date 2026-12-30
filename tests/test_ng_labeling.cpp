// Ng-path labeling bounds at the root (#251) and in reduced-cost fixing (#252),
// against every elementary route of small graphs and against the walk labeling
// they replace.
#include "core/io.h"
#include "core/problem.h"
#include "model/model.h"
#include "preprocess/edge_elimination.h"
#include "preprocess/ng_labeling.h"

#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <chrono>
#include <cstdint>
#include <functional>
#include <iostream>
#include <iterator>
#include <latch>
#include <limits>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#include <streambuf>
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
// satisfies all capacity rows, and all edge rows within the tolerance of
// Problem::satisfies_edge_rows.
std::vector<Route> all_routes(const cptp::Problem& prob) {
    const auto& graph = prob.graph();
    const auto rows = static_cast<size_t>(prob.num_capacities());
    const auto edge_rows = static_cast<size_t>(prob.num_edge_rows());
    std::vector<Route> out;
    std::vector<char> on(static_cast<size_t>(prob.num_nodes()), 0);
    std::vector<double> load(rows, 0.0);
    std::vector<double> amount(edge_rows, 0.0);
    Route route;
    auto edge_rows_fit = [&] {
        for (size_t r = 0; r < edge_rows; ++r) {
            if (amount[r] > prob.edge_rows()[r].limit + 9e-7) {
                return false;
            }
        }
        return true;
    };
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
        for (size_t r = 0; r < edge_rows; ++r) {
            amount[r] += prob.edge_rows()[r].node_amounts[static_cast<size_t>(u)];
        }
        const auto amount_here = amount;
        on[static_cast<size_t>(u)] = 1;
        route.nodes.push_back(u);
        route.cost -= prob.profit(u);
        if (fits() && edge_rows_fit()) {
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
                    for (size_t r = 0; r < edge_rows; ++r) {
                        amount[r] += prob.edge_rows()[r].edge_amounts[static_cast<size_t>(e)];
                    }
                    if (!closes) {
                        visit(v);
                    } else if (edge_rows_fit()) {
                        out.push_back(route);
                    }
                    amount = amount_here;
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
// Fronts by row 0's load are there when `by_load`, else none are.
size_t require_valid(const cptp::Problem& prob, const pre::NgBounds& ng, bool by_load = true) {
    const auto n = static_cast<size_t>(prob.num_nodes());
    const auto m = static_cast<size_t>(prob.num_edges());
    REQUIRE(ng.f.size() == n);
    REQUIRE(ng.b.size() == n);
    REQUIRE(ng.front_f.size() == (by_load ? n : 0));
    REQUIRE(ng.front_b.size() == (by_load ? n : 0));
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
                               (!by_load || covered(ng.front_f[vi], cost, load, load_tol));
            if (prob.is_tour() && i == 0) {
                continue;  // from the depot on: the whole tour, not a part
            }
            const double rest = r.cost - cost - prob.profit(v) - corr;
            const double rest_load =
                total - load + prob.demand(v) + (prob.is_tour() ? prob.demand(prob.source()) : 0.0);
            suffixes_covered = suffixes_covered && ng.b[vi] <= rest + kTol &&
                               (!by_load || covered(ng.front_b[vi], rest, rest_load, load_tol));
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
    int32_t edge_rows = 0;
    double limit = 14.0;       // of every edge row, times scale
    double idle = 0.0;         // chance that an edge or node consumes nothing in an edge row
    bool free_travel = false;  // every edge costs 0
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
    std::uniform_int_distribution<int> amount(1, 5);
    std::vector<cptp::EdgeResourceRow> edge_rows(static_cast<size_t>(shape.edge_rows));
    for (auto& row : edge_rows) {
        const auto draw = [&] { return coin(rng) < shape.idle ? 0.0 : amount(rng) * shape.scale; };
        row.edge_amounts.resize(edges.size());
        row.node_amounts.resize(n);
        std::ranges::generate(row.edge_amounts, draw);
        std::ranges::generate(row.node_amounts, draw);
        row.limit = shape.limit * shape.scale;
    }
    if (shape.free_travel) {
        std::ranges::fill(costs, 0.0);
    }
    cptp::Problem prob;
    prob.build(shape.nodes, edges, costs, profits, demands,
               std::vector<double>(static_cast<size_t>(shape.rows), shape.capacity * shape.scale),
               0, shape.tour ? 0 : shape.nodes - 1, edge_rows);
    return prob;
}

constexpr std::array kRowChoices = {pre::NgRows::kFirst, pre::NgRows::kCapacity, pre::NgRows::kEdge,
                                    pre::NgRows::kBoth, pre::NgRows::kSurrogate};
constexpr std::array kRowNames = {"first", "capacity", "edge", "both", "surrogate"};

// Whether a choice comes to capacity row 0 alone, which its fronts are by.
bool carries_row_0(const cptp::Problem& prob, pre::NgRows rows) {
    const auto carried = pre::ng_carried_rows(prob, rows);
    return carried.edge.empty() && carried.capacity == std::vector<int32_t>{0};
}

pre::NgBounds root_bounds(const cptp::Problem& prob, pre::NgRows rows) {
    return pre::ng_root_bounds(prob, 0, pre::kNoLabelingDeadline, rows);
}

// Every choice's root bounds are valid. Returns the number of routes.
size_t require_all_choices_valid(const cptp::Problem& prob) {
    size_t routes = 0;
    for (size_t i = 0; i < kRowChoices.size(); ++i) {
        INFO("rows " << kRowNames.at(i));
        const auto rows = kRowChoices.at(i);
        routes = require_valid(prob, root_bounds(prob, rows), carries_row_0(prob, rows));
    }
    return routes;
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
              prob.capacities(), prob.source(), prob.target(), prob.edge_rows());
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

// Two groups of customers, 1..4 at the source and 6..9 at the target, that
// only the hub, node 5, joins cheaply: from one group straight to the other
// costs 40. The numbers are fixed, not drawn, as the standard's distributions
// may differ between libraries.
constexpr int32_t kHub = 5;

cptp::Problem hub_problem() {
    constexpr int32_t kTarget = 10;
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int32_t u = 0; u < kTarget; ++u) {
        for (int32_t v = u + 1; v <= kTarget; ++v) {
            const bool at_source = u == 0 && v < kHub;
            const bool at_target = v == kTarget && u > kHub;
            const bool inside = u > 0 && v < kTarget && (v <= kHub || u >= kHub);
            const bool across = u > 0 && v < kTarget && u < kHub && v > kHub;
            if (at_source || at_target || inside) {
                edges.push_back({u, v});
                costs.push_back(1.0 + (((3 * u) + (5 * v)) % 7));
            } else if (across) {
                edges.push_back({u, v});
                costs.push_back(40.0);
            }
        }
    }
    // Profits near the demands of the first row, and rows that disagree.
    const std::vector<std::vector<double>> demands = {
        {0, 23, 17, 29, 14, 0, 26, 19, 11, 28, 0},
        {0, 12, 27, 15, 25, 0, 11, 24, 29, 16, 0},
        {0, 28, 13, 11, 22, 0, 17, 29, 24, 12, 0},
    };
    const std::vector<double> profits = {0, 29, 24, 34, 21, 0, 33, 24, 18, 33, 0};
    cptp::Problem prob;
    prob.build(kTarget + 1, edges, costs, profits, demands, {85.0, 85.0, 85.0}, 0, kTarget);
    return prob;
}

// Customers 1..k in a line, each worth 10 and of demand 1 in a row with room
// for `room` of them. In the edge row only the two edges at the depot consume,
// so its load does not grow between customers, at no cost.
cptp::Problem idle_line(int32_t k, double room) {
    std::vector<cptp::Edge> edges = {{0, 1}, {0, k}};
    std::vector<double> amounts = {1.0, 1.0};
    for (int32_t v = 1; v < k; ++v) {
        edges.push_back({v, v + 1});
        amounts.push_back(0.0);
    }
    const auto n = static_cast<size_t>(k) + 1;
    std::vector<double> profits(n, 10.0);
    profits[0] = 0.0;
    std::vector<double> demands(n, 1.0);
    demands[0] = 0.0;
    cptp::Problem prob;
    prob.build(k + 1, edges, std::vector<double>(edges.size(), 0.0), profits, {demands}, {room}, 0,
               0, {{.edge_amounts = amounts, .node_amounts = {}, .limit = 2.0}});
    return prob;
}

// Four nodes, complete, with these demand rows and edge rows of one amount
// per edge and one per customer.
struct FlatRow {
    double edge = 0.0;
    double node = 0.0;
    double limit = 0.0;
};

cptp::Problem flat_problem(const std::vector<FlatRow>& capacity, const std::vector<FlatRow>& edge) {
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<std::vector<double>> demands;
    std::vector<double> capacities;
    demands.reserve(capacity.size());
    capacities.reserve(capacity.size());
    for (const FlatRow& row : capacity) {
        demands.push_back({0.0, row.node, row.node, row.node});
        capacities.push_back(row.limit);
    }
    std::vector<cptp::EdgeResourceRow> edge_rows;
    edge_rows.reserve(edge.size());
    for (const FlatRow& row : edge) {
        edge_rows.push_back({.edge_amounts = std::vector<double>(edges.size(), row.edge),
                             .node_amounts = {0.0, row.node, row.node, row.node},
                             .limit = row.limit});
    }
    cptp::Problem prob;
    prob.build(4, edges, std::vector<double>(edges.size(), 0.0), {0.0, 5.0, 6.0, 7.0}, demands,
               capacities, 0, 0, edge_rows);
    return prob;
}

void require_carried(const cptp::Problem& prob, pre::NgRows rows,
                     const std::vector<int32_t>& capacity, const std::vector<int32_t>& edge) {
    const auto carried = pre::ng_carried_rows(prob, rows);
    REQUIRE(carried.capacity == capacity);
    REQUIRE(carried.edge == edge);
}

// `prob` with one edge row more, of the same amount on every edge.
cptp::Problem with_flat_edge_row(const cptp::Problem& prob, double amount, double limit) {
    std::vector<cptp::Edge> edges;
    for (const auto e : prob.graph().edges()) {
        edges.push_back({prob.graph().edge_source(e), prob.graph().edge_target(e)});
    }
    auto rows = prob.edge_rows();
    rows.push_back({.edge_amounts = std::vector<double>(edges.size(), amount),
                    .node_amounts = {},
                    .limit = limit});
    cptp::Problem out;
    out.build(prob.num_nodes(), edges, prob.edge_costs(), prob.profits(), prob.demand_rows(),
              prob.capacities(), prob.source(), prob.target(), rows);
    return out;
}

// A solve on one thread, and what its log says of the settings and of the
// root's bounds: the settings line, and the lines with the bound at the target
// and the edges eliminated, each up to its time.
struct LoggedSolve {
    cptp::SolveResult result;
    std::string settings;
    std::vector<std::string> root;
    std::string log;  // all of it
};

LoggedSolve logged_solve(const cptp::Problem& prob, const cptp::SolverOptions& more) {
    cptp::SolverOptions opts = {
        {"time_limit", "30"}, {"output_flag", "true"}, {"threads", "1"}, {"parallel", "off"}};
    opts.insert(opts.end(), more.begin(), more.end());
    LoggedSolve out;
    std::ostringstream log;
    {
        // The Model's logger writes to std::cout.
        struct CoutRedirect {
            std::streambuf* old;
            ~CoutRedirect() { std::cout.rdbuf(old); }
        } redirect{std::cout.rdbuf(log.rdbuf())};
        cptp::Model model;
        model.set_problem(prob);
        out.result = model.solve(opts);
    }
    out.log = log.str();
    std::istringstream lines(out.log);
    for (std::string line; std::getline(lines, line);) {
        if (line.contains("Settings  :")) {
            out.settings = line;
        } else if (line.contains("fwd[target]=") || line.contains("eliminated=")) {
            out.root.push_back(line.substr(0, line.find("time=")));
        }
    }
    return out;
}

// branching_problem with two customers more, joined to each other and to
// customers 1 to 3, between which going back and forth pays. At `demand` 0
// that never ends by load, so the walk labeling gives no bounds.
cptp::Problem with_pair(const cptp::Problem& prob, double demand) {
    const int32_t a = prob.num_nodes();
    const int32_t b = a + 1;
    std::vector<cptp::Edge> edges;
    for (const auto e : prob.graph().edges()) {
        edges.push_back({prob.graph().edge_source(e), prob.graph().edge_target(e)});
    }
    std::vector<double> costs = prob.edge_costs();
    for (int32_t v = 1; v <= 3; ++v) {
        edges.push_back({v, a});
        edges.push_back({v, b});
        costs.insert(costs.end(), {4.0, 5.0});
    }
    edges.push_back({a, b});
    costs.push_back(1.0);
    std::vector<double> profits = prob.profits();
    profits.insert(profits.end(), {3.0, 3.0});
    auto demands = prob.demand_rows();
    for (auto& row : demands) {
        row.insert(row.end(), {demand, demand});
    }
    cptp::Problem out;
    out.build(b + 1, edges, costs, profits, demands, prob.capacities(), prob.source(),
              prob.target());
    return out;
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
        const auto ng = root_bounds(prob, pre::NgRows::kFirst);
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

TEST_CASE("Ng labeling: a solve takes the root's bounds from ng-paths by default (#251)",
          "[labeling][model][ng]") {
    std::mt19937 rng(2514);
    for (const bool tour : {true, false}) {
        int others = 0;  // without an edge row, where the walk labeling's bounds are others
        for (int trial = 0; trial < 12; ++trial) {
            INFO("tour " << tour << " trial " << trial);
            const auto plain = random_problem(rng, {.tour = tour, .capacity = 9.0});
            // At most three edges, where the capacity row has room for more.
            const auto tight =
                with_flat_edge_row(random_problem(rng, {.tour = tour, .capacity = 20.0}), 1.0, 3.0);
            for (const auto* prob : {&plain, &tight}) {
                const auto by_default = logged_solve(*prob, {});
                const auto by_ng = logged_solve(*prob, {{"labeling_root", "ng"}});
                const auto by_walk = logged_solve(*prob, {{"labeling_root", "walk"}});
                REQUIRE_FALSE(by_ng.root.empty());
                REQUIRE(by_default.root == by_ng.root);
                REQUIRE_FALSE(by_default.settings.contains("labeling_root="));
                REQUIRE_FALSE(by_ng.settings.contains("labeling_root="));
                REQUIRE(by_walk.settings.contains("labeling_root=walk"));
                if (prob == &tight) {
                    REQUIRE(by_default.root != by_walk.root);
                } else {
                    others += by_default.root == by_walk.root ? 0 : 1;
                }
            }
        }
        REQUIRE(others > 0);
    }
}

TEST_CASE("Ng labeling: the default solve is right where ng-paths give no bounds (#251)",
          "[labeling][model][ng]") {
    // Too many customers that consume nothing on the edge row the ng-paths
    // carry; the walk labeling is on the capacity row, and its bounds stay.
    const auto idle = idle_line(80, 3.0);
    REQUIRE(pre::ng_root_bounds(idle).empty());
    const auto kept = logged_solve(idle, {});
    INFO(kept.log);
    REQUIRE(kept.result.is_optimal());
    REQUIRE_THAT(kept.result.objective, WithinAbs(best_cost(idle), 1e-6));
    REQUIRE_FALSE(kept.root.empty());
    REQUIRE(kept.root == logged_solve(idle, {{"labeling_root", "walk"}}).root);

    // Neither labeling gives any.
    const auto line = weightless_line(80);
    REQUIRE(pre::ng_root_bounds(line).empty());
    const auto none = logged_solve(line, {});
    REQUIRE(none.result.is_optimal());
    REQUIRE_THAT(none.result.objective, WithinAbs(best_cost(line), 1e-6));
    REQUIRE(none.root.empty());

    // Loads whose sum is no number, under no limit: the library refuses them.
    const auto endless = flat_problem({{.node = 1e308, .limit = kInf}}, {});
    REQUIRE(pre::ng_root_bounds(endless).empty());
    const auto refused = logged_solve(endless, {});
    REQUIRE(refused.result.is_optimal());
    REQUIRE_THAT(refused.result.objective, WithinAbs(best_cost(endless), 1e-6));
}

TEST_CASE("Ng labeling: out of work, a solve has the walk labeling's bounds (#251)",
          "[labeling][model][ng]") {
    std::mt19937 rng(2515);
    for (const bool tour : {true, false}) {
        INFO("tour " << tour);
        // Little room in the capacity row, so the walk labeling is short, and
        // much in the edge row, which the ng-paths carry.
        const auto prob = random_problem(
            rng, {.nodes = 9, .tour = tour, .capacity = 6.0, .edge_rows = 1, .limit = 60.0});
        const auto walk_ends = [&](int64_t pops) {
            return !pre::labeling_from(prob, prob.source(), pops).empty() &&
                   !pre::labeling_from(prob, prob.target(), pops).empty();
        };
        int64_t pops = 1;
        while (!walk_ends(pops)) {
            ++pops;
        }
        const auto spent = pre::ng_root_bounds(prob, pops);
        REQUIRE(spent.empty());
        REQUIRE_FALSE(spent.timed_out);

        const std::string budget = std::to_string(pops);
        const auto by_default = logged_solve(prob, {{"labeling_max_queue_pops", budget}});
        const auto by_walk =
            logged_solve(prob, {{"labeling_max_queue_pops", budget}, {"labeling_root", "walk"}});
        INFO(by_default.log);
        REQUIRE_FALSE(by_walk.root.empty());
        REQUIRE(by_default.root == by_walk.root);
        REQUIRE(by_default.result.is_optimal());
        REQUIRE_THAT(by_default.result.objective, WithinAbs(best_cost(prob), 1e-6));
    }
}

TEST_CASE("Ng labeling: ng-paths run last, in the time the walk labelings leave (#251)",
          "[labeling][model][ng]") {
    // All share one deadline, so the order is what keeps ng-paths from using
    // up the time of the others. The log has a line from each.
    const auto solve = logged_solve(idle_line(80, 3.0),
                                    {{"labeling_rows", "vector"}, {"all_pairs_bounds", "true"}});
    INFO(solve.log);
    const auto walk = solve.log.find("vector labels:");
    const auto all_pairs = solve.log.find("all_pairs_reachable=");
    const auto ng = solve.log.find("ng-path labeling gave no bounds");
    REQUIRE(ng != std::string::npos);
    REQUIRE(walk < all_pairs);
    REQUIRE(all_pairs < ng);
}

TEST_CASE("Ng labeling: no reduced-cost fixing on bounds from ng-paths alone (#251)",
          "[labeling][model][ng][rc_fixing]") {
    std::mt19937 rng(2516);
    // The default strategy, and one that would run at every call.
    const cptp::SolverOptions often = {{"rc_fixing", "periodic"}, {"rc_fixing_interval", "1"}};
    for (const auto& strategy : {cptp::SolverOptions{}, often}) {
        // Without the warm start, so that the incumbent improves in the tree,
        // which the default strategy waits for.
        cptp::SolverOptions opts = {{"heu_ws", "false"}};
        opts.insert(opts.end(), strategy.begin(), strategy.end());
        opts.insert(opts.end(), kBranch.begin(), kBranch.end());
        int with_rounds = 0;
        for (int trial = 0; trial < 6; ++trial) {
            for (const bool tour : {true, false}) {
                INFO("trial " << trial << " tour " << tour << " often " << !strategy.empty());
                const auto base = branching_problem(rng, 1, tour);

                // The walk labeling fails, the ng-paths do not.
                const auto prob = with_pair(base, 0.0);
                REQUIRE(pre::labeling_from(prob, prob.source()).empty());
                const auto solve = logged_solve(prob, opts);
                INFO(solve.log);
                REQUIRE_FALSE(solve.root.empty());
                REQUIRE(solve.log.contains("bounds from ng-paths alone"));
                REQUIRE(solve.result.is_optimal());
                REQUIRE_THAT(solve.result.objective, WithinAbs(best_cost(prob), 1e-6));
                // The time of the rounds is 0 only when none ran.
                REQUIRE(solve.result.rc_time_seconds == 0.0);

                // Where the pair takes up load, both end, and rounds run.
                const auto heavy = logged_solve(with_pair(base, 1.0), opts);
                REQUIRE_FALSE(heavy.log.contains("bounds from ng-paths alone"));
                with_rounds += heavy.result.rc_time_seconds > 0.0 ? 1 : 0;
            }
        }
        REQUIRE(with_rounds > 0);
    }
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

TEST_CASE("Ng labeling: the deadline stops the setup and the completion bounds (#269)",
          "[labeling][ng][rc_fixing]") {
    std::mt19937 rng(269);
    for (const bool tour : {true, false}) {
        INFO("tour " << tour);
        const auto prob = random_problem(rng, {.tour = tour});
        const auto cut = random_costs(rng, prob);
        const auto next = random_costs(rng, prob);
        const auto want = pre::NgLabeling(prob).bounds(next.edges, next.profits);
        REQUIRE_FALSE(want.empty());

        // The looks at the clock in a round of `labeling` that its budget
        // stops at the first labels, found by letting each in turn be past
        // the deadline.
        const auto checks_before_labels = [&](auto&& labeling_for_round) {
            for (int64_t check = 1; check < 100000; ++check) {
                INFO("check " << check);
                pre::NgLabeling& labeling = labeling_for_round();
                labeling.expire_at_check(check);
                const auto out = labeling.bounds(cut.edges, cut.profits, 1);
                REQUIRE(out.empty());
                REQUIRE(out.edge_lb.empty());
                labeling.expire_at_check(0);
                if (!out.timed_out) {
                    return check - 1;
                }
                // Nothing of the stopped round is used.
                REQUIRE(same_bounds(labeling.bounds(next.edges, next.profits), want));
            }
            return int64_t{-1};
        };
        std::unique_ptr<pre::NgLabeling> fresh;
        const auto first = checks_before_labels([&]() -> pre::NgLabeling& {
            fresh = std::make_unique<pre::NgLabeling>(prob);
            return *fresh;
        });
        pre::NgLabeling reused(prob);
        REQUIRE(same_bounds(reused.bounds(next.edges, next.profits), want));
        const auto later = checks_before_labels([&]() -> pre::NgLabeling& { return reused; });

        // Three are there in any round: at its start, after the new costs and
        // at the first label. A later one has the completion bounds besides,
        // one pass a direction, and a first one the setup too: each
        // direction's arcs, counted and then laid.
        REQUIRE(later >= 3 + 2);
        REQUIRE(first >= later + 4);
    }
}

TEST_CASE("Ng labeling: a round past its deadline makes no object (#269)",
          "[labeling][ng][rc_fixing]") {
    std::mt19937 rng(2690);
    const auto past = std::chrono::steady_clock::now() - std::chrono::seconds(1);
    for (const bool tour : {true, false}) {
        INFO("tour " << tour);
        const auto prob = random_problem(rng, {.tour = tour});
        const auto costs = random_costs(rng, prob);
        const auto require_stopped = [&](pre::NgLabelingPool& pool) {
            const auto late = pool.bounds(costs.edges, costs.profits, 0, past);
            REQUIRE(late.empty());
            REQUIRE(late.edge_lb.empty());
            REQUIRE(late.timed_out);
        };

        // The pool keeps every object it makes, so between calls idle()
        // counts them.
        pre::NgLabelingPool pool(prob);
        for (int round = 0; round < 3; ++round) {
            require_stopped(pool);
            REQUIRE(pool.idle() == 0);
        }

        // With time left it makes one, which a late round leaves as it is.
        const auto want = pre::NgLabeling(prob).bounds(costs.edges, costs.profits);
        REQUIRE_FALSE(want.empty());
        for (int round = 0; round < 2; ++round) {
            REQUIRE(same_bounds(pool.bounds(costs.edges, costs.profits), want));
            REQUIRE(pool.idle() == 1);
            require_stopped(pool);
            REQUIRE(pool.idle() == 1);
        }
    }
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
    // No node is fixed to 1 on these graphs, so that is not required; the next
    // test has a graph where one is.
    REQUIRE(to_zero > 0);

    cptp::Model model;
    model.set_problem(random_problem(rng, {}));
    auto opts = kQuiet;
    opts.emplace_back("rc_fixing_labeling", "paths");
    REQUIRE_THROWS_AS(model.solve(opts), std::invalid_argument);
}

TEST_CASE("Reduced-cost fixing to 1 fixes a node and keeps the optimum (#269)",
          "[model][ng][rc_fixing]") {
    // A round fixes an open node to 1 when the bound on the routes without it
    // is above the upper limit, the incumbent's or the cutoff. So it takes a
    // limit near the optimum, and a gap that the root leaves to the tree, where
    // the rounds run: the demand rows and kBranch. It takes a node dearer to
    // avoid than that gap, the hub. And that node must still be open: were one
    // of its edges in every cheap route, HiGHS could fix that edge by its
    // reduced cost and then the node by the rows.
    const auto prob = hub_problem();
    double best = kInf;
    double best_without = kInf;
    for (const Route& r : all_routes(prob)) {
        best = std::min(best, r.cost);
        if (std::ranges::find(r.nodes, kHub) == r.nodes.end()) {
            best_without = std::min(best_without, r.cost);
        }
    }
    // There are routes without the hub, all of them much worse.
    REQUIRE(best_without < kInf);
    REQUIRE(best_without > best + 20.0);

    for (const char* labeling : {"walk", "ng"}) {
        INFO("labeling " << labeling);
        cptp::Model model;
        model.set_problem(prob);
        auto opts = kQuiet;
        // A cutoff above the optimum and no heuristics: the hub is fixed while
        // the optimum is still to be found, so a wrong fixing could lose it.
        const cptp::SolverOptions more = {{"threads", "1"},
                                          {"parallel", "off"},
                                          {"rc_fixing", "periodic"},
                                          {"rc_fixing_interval", "1"},
                                          {"rc_fixing_to_one", "true"},
                                          {"rc_fixing_labeling", labeling},
                                          {"cutoff", std::to_string(best + 6.0)},
                                          {"heu_ws", "false"},
                                          {"heu_lpg", "false"},
                                          {"mip_heuristic_effort", "0"},
                                          {"mip_heuristic_run_feasibility_jump", "false"},
                                          {"mip_heuristic_run_rins", "false"},
                                          {"mip_heuristic_run_rens", "false"},
                                          {"mip_heuristic_run_root_reduced_cost", "false"}};
        opts.insert(opts.end(), more.begin(), more.end());
        opts.insert(opts.end(), kBranch.begin(), kBranch.end());
        const auto result = model.solve(opts);
        REQUIRE(result.is_optimal());
        REQUIRE_THAT(result.objective, WithinAbs(best, 1e-6));
        REQUIRE(result.rc_fix1_count > 0);
    }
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
    // The walk labeling at the root leaves edges for the rounds to fix, which
    // ng-paths there eliminate before the tree.
    const auto result = model.solve({{"output_flag", "false"},
                                     {"time_limit", "120"},
                                     {"labeling_root", "walk"},
                                     {"parallel", "on"},
                                     {"threads", "4"},
                                     {"rc_fixing", "periodic"},
                                     {"rc_fixing_interval", "5"},
                                     {"rc_fixing_labeling", "ng"}});
    REQUIRE(result.is_optimal());
    REQUIRE_THAT(result.objective, WithinAbs(-74278.0, 1.0));
    REQUIRE(result.rc_fix0_count > 0);
}

TEST_CASE("Ng labeling rows: every choice is valid for every route of small graphs (#253)",
          "[labeling][ng][edge_rows]") {
    std::mt19937 rng(253);
    size_t routes = 0;
    for (int trial = 0; trial < 24; ++trial) {
        for (const bool tour : {true, false}) {
            for (const bool free_travel : {true, false}) {
                for (int32_t edge_rows = 1; edge_rows <= 3; ++edge_rows) {
                    INFO("trial " << trial << " tour " << tour << " free " << free_travel
                                  << " edge rows " << edge_rows);
                    const auto prob = random_problem(rng, {.nodes = 6 + (trial % 2),
                                                           .rows = 1 + (trial % 3),
                                                           .tour = tour,
                                                           .density = trial % 4 == 0 ? 0.6 : 1.0,
                                                           .capacity = 8.0 + (2.0 * (trial % 5)),
                                                           .edge_rows = edge_rows,
                                                           .limit = 14.0 + (4.0 * (trial % 4)),
                                                           .idle = trial % 3 == 0 ? 0.5 : 0.0,
                                                           .free_travel = free_travel});
                    routes += require_all_choices_valid(prob);
                }
            }
        }
    }
    REQUIRE(routes > 0);
}

TEST_CASE("Ng labeling rows: fractional, zero, huge and missing limits (#253)",
          "[labeling][ng][edge_rows]") {
    std::mt19937 rng(2531);
    const std::vector<std::pair<std::string, Shape>> shapes = {
        {"tenths, routes at exactly the limit", {.scale = 0.1, .edge_rows = 2, .limit = 20.0}},
        {"tiny", {.scale = 1e-3, .edge_rows = 2, .limit = 20.0}},
        {"limit 0", {.edge_rows = 1, .limit = 0.0, .idle = 0.9}},
        {"no edge limit", {.rows = 2, .edge_rows = 1, .limit = 1e18}},
        {"no edge row", {.rows = 2}},
        {"no capacity limit", {.capacity = 1e18, .edge_rows = 2, .limit = 20.0}},
        {"capacity 0", {.least_demand = 0, .capacity = 0.0, .edge_rows = 1, .limit = 20.0}},
        {"no limit", {.capacity = 1e18, .edge_rows = 1, .limit = 1e18}},
        {"nothing consumed", {.least_demand = 0, .edge_rows = 2, .idle = 0.8}},
    };
    for (const auto& [name, base] : shapes) {
        size_t routes = 0;
        for (int trial = 0; trial < 40; ++trial) {
            for (const bool tour : {true, false}) {
                Shape shape = base;
                shape.tour = tour;
                shape.free_travel = trial % 2 == 0;
                INFO(name << " trial " << trial << " tour " << tour);
                routes += require_all_choices_valid(random_problem(rng, shape));
            }
        }
        INFO(name);
        REQUIRE(routes > 0);
    }
}

TEST_CASE("Ng labeling rows: valid under any costs, and a stop leaves no bounds (#253)",
          "[labeling][ng][edge_rows]") {
    std::mt19937 rng(2532);
    const auto past = std::chrono::steady_clock::now() - std::chrono::seconds(1);
    for (int trial = 0; trial < 6; ++trial) {
        for (const bool tour : {true, false}) {
            const auto prob = random_problem(
                rng, {.tour = tour, .least_demand = trial % 2, .edge_rows = 2, .idle = 0.3});
            for (size_t i = 0; i < kRowChoices.size(); ++i) {
                INFO("trial " << trial << " tour " << tour << " rows " << kRowNames.at(i));
                const auto rows = kRowChoices.at(i);
                pre::NgLabeling reused(prob, pre::NgCosts::kAny, rows);
                for (int round = 0; round < 3; ++round) {
                    const auto costs = random_costs(rng, prob);
                    require_valid(with_costs(prob, costs),
                                  reused.bounds(costs.edges, costs.profits),
                                  carries_row_0(prob, rows));
                    const auto spent = reused.bounds(costs.edges, costs.profits, 1);
                    REQUIRE(spent.empty());
                    REQUIRE_FALSE(spent.timed_out);
                    const auto late = reused.bounds(costs.edges, costs.profits, 0, past);
                    REQUIRE(late.empty());
                    REQUIRE(late.timed_out);
                }
            }
        }
    }
}

TEST_CASE("Ng labeling rows: first is capacity row 0 alone, to the last bit (#253)",
          "[labeling][ng][edge_rows]") {
    std::mt19937 rng(2533);
    for (int trial = 0; trial < 20; ++trial) {
        for (const bool tour : {true, false}) {
            INFO("trial " << trial << " tour " << tour);
            const auto prob = random_problem(rng, {.rows = 2,
                                                   .tour = tour,
                                                   .scale = trial % 2 == 0 ? 1.0 : 0.1,
                                                   .least_demand = trial % 3 == 0 ? 0 : 1,
                                                   .edge_rows = 2});
            cptp::Problem alone;
            std::vector<cptp::Edge> edges;
            for (const auto e : prob.graph().edges()) {
                edges.push_back({prob.graph().edge_source(e), prob.graph().edge_target(e)});
            }
            alone.build(prob.num_nodes(), edges, prob.edge_costs(), prob.profits(), prob.demands(),
                        prob.capacity(), prob.source(), prob.target());
            const auto want = root_bounds(alone, pre::NgRows::kFirst);
            REQUIRE(same_bounds(root_bounds(prob, pre::NgRows::kFirst), want));
            // A choice without its row carries the same.
            REQUIRE(same_bounds(root_bounds(alone, pre::NgRows::kEdge), want));
            REQUIRE(same_bounds(root_bounds(alone, pre::NgRows::kBoth), want));
            REQUIRE(same_bounds(root_bounds(alone, pre::NgRows::kSurrogate), want));
        }
    }
}

TEST_CASE("Ng labeling rows: without edge rows the default is first (#253)",
          "[labeling][model][ng][edge_rows]") {
    std::mt19937 rng(2535);
    for (const bool tour : {true, false}) {
        for (const int32_t rows : {1, 3}) {
            int others = 0;         // where another capacity row gives other bounds
            int others_solved = 0;  // and the solver's log shows it
            for (int trial = 0; trial < 12; ++trial) {
                INFO("tour " << tour << " rows " << rows << " trial " << trial);
                const auto prob =
                    random_problem(rng, {.rows = rows, .tour = tour, .capacity = 9.0});
                const auto first = root_bounds(prob, pre::NgRows::kFirst);
                REQUIRE_FALSE(first.empty());
                REQUIRE(same_bounds(pre::ng_root_bounds(prob), first));
                others += same_bounds(root_bounds(prob, pre::NgRows::kCapacity), first) ? 0 : 1;

                // The solver's own default.
                const auto by_default = logged_solve(prob, {{"labeling_root", "ng"}});
                const auto by_first =
                    logged_solve(prob, {{"labeling_root", "ng"}, {"labeling_root_rows", "first"}});
                const auto by_capacity = logged_solve(
                    prob, {{"labeling_root", "ng"}, {"labeling_root_rows", "capacity"}});
                REQUIRE_FALSE(by_first.root.empty());
                REQUIRE(by_default.root == by_first.root);
                others_solved += by_capacity.root == by_first.root ? 0 : 1;
            }
            // With several rows the cases tell row 0 from the tightest one.
            REQUIRE((others > 0) == (rows > 1));
            REQUIRE((others_solved > 0) == (rows > 1));
        }
    }
}

TEST_CASE("Ng labeling rows: with an edge row the default is edge (#253)",
          "[labeling][model][ng][edge_rows]") {
    std::mt19937 rng(2536);
    for (const bool tour : {true, false}) {
        for (const int32_t rows : {1, 3}) {
            INFO("tour " << tour << " rows " << rows);
            // At most three edges, where capacity row 0 has room for more.
            const auto prob = with_flat_edge_row(
                random_problem(rng, {.rows = rows, .tour = tour, .capacity = 20.0}), 1.0, 3.0);
            const auto edge = root_bounds(prob, pre::NgRows::kEdge);
            REQUIRE_FALSE(edge.empty());
            REQUIRE(same_bounds(pre::ng_root_bounds(prob), edge));
            REQUIRE(edge.edge_lb != root_bounds(prob, pre::NgRows::kFirst).edge_lb);

            // The solver's own default, and which choice its settings line names.
            const auto by_default = logged_solve(prob, {{"labeling_root", "ng"}});
            const auto by_edge =
                logged_solve(prob, {{"labeling_root", "ng"}, {"labeling_root_rows", "edge"}});
            const auto by_first =
                logged_solve(prob, {{"labeling_root", "ng"}, {"labeling_root_rows", "first"}});
            REQUIRE_FALSE(by_edge.root.empty());
            REQUIRE(by_default.root == by_edge.root);
            REQUIRE(by_default.root != by_first.root);
            REQUIRE_FALSE(by_default.settings.contains("labeling_root="));  // ng is the default
            REQUIRE_FALSE(by_default.settings.contains("labeling_root_rows"));
            REQUIRE_FALSE(by_edge.settings.contains("labeling_root_rows"));
            REQUIRE(by_first.settings.contains("labeling_root_rows=first"));
        }
    }
}

TEST_CASE("Ng labeling rows: a walk root and reduced-cost fixing do not depend on them (#253)",
          "[labeling][model][ng][rc_fixing][edge_rows]") {
    std::mt19937 rng(2537);
    int64_t to_zero = 0;
    for (int trial = 0; trial < 6; ++trial) {
        for (const bool tour : {true, false}) {
            INFO("trial " << trial << " tour " << tour);
            const auto prob =
                with_flat_edge_row(branching_problem(rng, 1 + (trial % 2), tour), 1.0, 6.0);

            // The rounds in the tree carry capacity row 0, not the edge row.
            const auto costs = random_costs(rng, prob);
            pre::NgLabelingPool pool(prob);
            const auto round = pool.bounds(costs.edges, costs.profits);
            REQUIRE_FALSE(round.empty());
            const auto carrying = [&](pre::NgRows rows) {
                return pre::NgLabeling(prob, pre::NgCosts::kAny, rows)
                    .bounds(costs.edges, costs.profits);
            };
            REQUIRE(same_bounds(round, carrying(pre::NgRows::kFirst)));
            REQUIRE(round.edge_lb != carrying(pre::NgRows::kEdge).edge_lb);

            // The same solve whatever the option says, labeling_root being walk.
            const cptp::SolverOptions walk = {{"labeling_root", "walk"}};
            cptp::SolverOptions fixing = {{"labeling_root", "walk"},
                                          {"rc_fixing", "periodic"},
                                          {"rc_fixing_interval", "1"},
                                          {"rc_fixing_labeling", "ng"}};
            fixing.insert(fixing.end(), kBranch.begin(), kBranch.end());
            for (const auto& base : {walk, fixing}) {
                const bool fixes = base.size() > walk.size();
                const auto want = logged_solve(prob, base);
                REQUIRE(want.result.is_optimal());
                REQUIRE_THAT(want.result.objective, WithinAbs(best_cost(prob), 1e-6));
                REQUIRE_FALSE(want.root.empty());
                to_zero += fixes ? want.result.rc_fix0_count : 0;
                for (const char* rows : kRowNames) {
                    INFO("rows " << rows << " fixing " << fixes);
                    auto opts = base;
                    opts.emplace_back("labeling_root_rows", rows);
                    const auto got = logged_solve(prob, opts);
                    REQUIRE(got.root == want.root);
                    REQUIRE(got.result.objective == want.result.objective);
                    REQUIRE(got.result.nodes == want.result.nodes);
                    REQUIRE(got.result.simplex_iterations == want.result.simplex_iterations);
                    REQUIRE(got.result.rc_fix0_count == want.result.rc_fix0_count);
                    REQUIRE(got.result.rc_fix1_count == want.result.rc_fix1_count);
                }
            }
        }
    }
    REQUIRE(to_zero > 0);
}

TEST_CASE("Ng labeling rows: which rows a choice carries (#253)", "[labeling][ng][edge_rows]") {
    using enum pre::NgRows;
    // 3 and 2 customers fit in the capacity rows; 2 and 1 in the edge rows.
    const auto prob = flat_problem({{.node = 2.0, .limit = 6.0}, {.node = 3.0, .limit = 6.0}},
                                   {{.edge = 1.0, .limit = 3.0}, {.node = 1.0, .limit = 1.0}});
    require_carried(prob, kFirst, {0}, {});
    require_carried(prob, kCapacity, {1}, {});
    require_carried(prob, kEdge, {}, {1});
    require_carried(prob, kBoth, {1}, {1});
    require_carried(prob, kSurrogate, {0, 1}, {0, 1});

    // Ties: 2 customers fit in each row, at 5/6, 6/9 and 6/9 of its total.
    require_carried(
        flat_problem(
            {{.node = 2.0, .limit = 5.0}, {.node = 3.0, .limit = 6.0}, {.node = 3.0, .limit = 6.0}},
            {}),
        kCapacity, {1}, {});

    // Limits of 0 and none count as no row.
    const auto no_edge = flat_problem({{.node = 1.0, .limit = 3.0}, {.node = 1.0, .limit = 2.0}},
                                      {{.edge = 1.0, .limit = 0.0}, {.edge = 1.0, .limit = 1e17}});
    require_carried(no_edge, kEdge, {0}, {});
    require_carried(no_edge, kBoth, {1}, {});
    require_carried(no_edge, kSurrogate, {0, 1}, {});
    const auto no_capacity =
        flat_problem({{.node = 1.0, .limit = 1e17}}, {{.edge = 1.0, .limit = 3.0}});
    require_carried(no_capacity, kCapacity, {0}, {});
    require_carried(no_capacity, kBoth, {}, {0});
    require_carried(no_capacity, kSurrogate, {}, {0});
    const auto neither = flat_problem({{.node = 1.0, .limit = 1e17}}, {});
    for (const auto rows : kRowChoices) {
        require_carried(neither, rows, {0}, {});
    }

    for (size_t i = 0; i < kRowChoices.size(); ++i) {
        REQUIRE(pre::parse_ng_rows(kRowNames.at(i)) == kRowChoices.at(i));
        REQUIRE(pre::ng_rows_name(kRowChoices.at(i)) == kRowNames.at(i));
    }
    REQUIRE_THROWS_AS(pre::parse_ng_rows("all"), std::invalid_argument);
}

TEST_CASE("Ng labeling rows: an edge row is stronger than row 0 at no travel cost (#253)",
          "[labeling][ng][edge_rows]") {
    using enum pre::NgRows;
    // Every customer fits in the capacity row; the battery takes three edges,
    // so two customers, the best being 2 and 3.
    const FlatRow roomy{.node = 1.0, .limit = 3.0};
    const auto battery = flat_problem({roomy}, {{.edge = 1.0, .limit = 3.0}});
    REQUIRE(require_all_choices_valid(battery) > 0);
    REQUIRE_THAT(std::ranges::min(root_bounds(battery, kFirst).edge_lb), WithinAbs(-18.0, kTol));
    for (const auto rows : {kEdge, kBoth}) {
        const auto ng = root_bounds(battery, rows);
        REQUIRE_THAT(std::ranges::min(ng.edge_lb), WithinAbs(-13.0, kTol));
        REQUIRE_THAT(ng.edge_lb[0], WithinAbs(-12.0, kTol));  // {0, 1}: 1 and 3
    }

    // The same from amounts at the customers alone.
    const auto hover = flat_problem({roomy}, {{.node = 1.0, .limit = 2.0}});
    REQUIRE(require_all_choices_valid(hover) > 0);
    REQUIRE_THAT(std::ranges::min(root_bounds(hover, kEdge).edge_lb), WithinAbs(-13.0, kTol));

    // A depot edge flown both ways counts twice: at limit 2 one customer.
    const auto there_and_back = flat_problem({roomy}, {{.edge = 1.0, .limit = 2.0}});
    REQUIRE_THAT(std::ranges::min(root_bounds(there_and_back, kEdge).edge_lb),
                 WithinAbs(-7.0, kTol));
    const auto grounded = flat_problem({roomy}, {{.edge = 1.0, .limit = 1.5}});
    REQUIRE(std::ranges::min(root_bounds(grounded, kEdge).edge_lb) >= kInf);
}

TEST_CASE("Ng labeling rows: amounts at the terminals of a path count (#253)",
          "[labeling][ng][edge_rows]") {
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    const std::vector<double> none(edges.size(), 0.0);
    const auto with_limit = [&](double limit) {
        cptp::Problem prob;
        prob.build(4, edges, none, {1.0, 5.0, 6.0, 2.0}, {{0.0, 1.0, 1.0, 0.0}}, {5.0}, 0, 3,
                   {{.edge_amounts = none, .node_amounts = {1.0, 1.0, 1.0, 1.0}, .limit = limit}});
        return prob;
    };
    // The terminals take 2, so one customer fits in 3 and none in 2.
    const auto one = with_limit(3.0);
    REQUIRE(require_all_choices_valid(one) > 0);
    const auto ng = root_bounds(one, pre::NgRows::kEdge);
    REQUIRE_THAT(ng.edge_lb[0], WithinAbs(-8.0, kTol));
    REQUIRE_THAT(ng.edge_lb[1], WithinAbs(-9.0, kTol));
    REQUIRE(ng.edge_lb[3] >= kInf);  // {1, 2} needs both
    const auto direct = root_bounds(with_limit(2.0), pre::NgRows::kEdge);
    REQUIRE_THAT(direct.edge_lb[2], WithinAbs(-3.0, kTol));
    REQUIRE(direct.edge_lb[0] >= kInf);
}

TEST_CASE("Ng labeling rows: customers that consume nothing on the row carried (#253)",
          "[labeling][ng][edge_rows]") {
    using enum pre::NgRows;
    // Going back and forth between two of them pays, and never ends by load.
    const auto small = idle_line(12, 12.0);
    REQUIRE(require_all_choices_valid(small) > 0);
    for (const double lb : root_bounds(small, kEdge).edge_lb) {
        REQUIRE_THAT(lb, WithinAbs(-120.0, kTol));  // all 12, once round
    }

    // Too many for an ng-set: no bounds, unless another row carried ends it.
    const auto large = idle_line(80, 3.0);
    const auto none = root_bounds(large, kEdge);
    REQUIRE(none.empty());
    REQUIRE_FALSE(none.timed_out);
    for (const auto rows : {kFirst, kCapacity, kBoth, kSurrogate}) {
        require_valid(large, root_bounds(large, rows), carries_row_0(large, rows));
    }

    // Amounts lost in the sum of a load count as nothing: one that is not 0
    // would let a cycle run on without the ng-sets knowing.
    auto rows = small.edge_rows();
    for (auto& a : rows[0].edge_amounts) {
        a = a > 0.0 ? a : 1e-20;
    }
    std::vector<cptp::Edge> edges;
    for (const auto e : small.graph().edges()) {
        edges.push_back({small.graph().edge_source(e), small.graph().edge_target(e)});
    }
    cptp::Problem dust;
    dust.build(small.num_nodes(), edges, small.edge_costs(), small.profits(), small.demand_rows(),
               small.capacities(), 0, 0, rows);
    REQUIRE(require_all_choices_valid(dust) > 0);
}

TEST_CASE("Ng labeling rows: labeling_root_rows keeps the optimum (#253)",
          "[model][ng][edge_rows]") {
    std::mt19937 rng(2534);
    const auto solve = [](const cptp::Problem& prob, const char* root, const char* rows) {
        cptp::Model model;
        model.set_problem(prob);
        auto opts = kQuiet;
        opts.emplace_back("labeling_root", root);
        opts.emplace_back("labeling_root_rows", rows);
        return model.solve(opts);
    };
    for (int trial = 0; trial < 6; ++trial) {
        for (const bool tour : {true, false}) {
            const auto prob = random_problem(rng, {.rows = 1 + (trial % 2),
                                                   .tour = tour,
                                                   .edge_rows = 1 + (trial % 3),
                                                   .limit = 20.0,
                                                   .idle = trial % 2 == 0 ? 0.0 : 0.3,
                                                   .free_travel = trial % 3 != 0});
            const double best = best_cost(prob);
            REQUIRE(best < kInf);
            for (const char* root : {"walk", "ng"}) {
                for (const char* rows : kRowNames) {
                    INFO("trial " << trial << " tour " << tour << " root " << root << " rows "
                                  << rows);
                    const auto result = solve(prob, root, rows);
                    REQUIRE(result.is_optimal());
                    REQUIRE_THAT(result.objective, WithinAbs(best, 1e-6));
                }
            }
        }
    }
    REQUIRE_THROWS_AS(solve(random_problem(rng, {}), "ng", "tightest"), std::invalid_argument);
}
