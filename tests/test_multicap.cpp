// m capacity rows end to end (#90): build, loaders, heuristic residuals, and
// solves where a solution must satisfy every row.
#include "core/digraph.h"
#include "core/gomory_hu.h"
#include "core/io.h"
#include "core/problem.h"
#include "heuristic/primal_heuristic.h"
#include "model/hyperplane.h"
#include "model/model.h"
#include "preprocess/edge_elimination.h"
#include "sep/multistar_separator.h"
#include "sep/rci_separator.h"
#include "sep/rglm_separator.h"
#include "sep/separation_context.h"
#include "sep/separator.h"

#include <algorithm>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <locale>
#include <memory>
#include <numeric>
#include <random>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <utility>
#include <vector>

using Catch::Matchers::WithinAbs;

namespace {

const cptp::SolverOptions kQuiet = {
    {"time_limit", "30"},
    {"output_flag", "false"},
};

// Complete graph on depot 0 and customers 1..3, every edge costs 1, so a tour
// through j customers costs j + 1 (one customer: depot edge twice, cost 2).
// Profits 12, 10, 11. The rows:
//   row 0: d = (0, 1, 1, 1), Q = 3 -> all three fit: 33 - 4 = -29
//   row 1: d = (0, 2, 2, 1), Q = 3 -> {1, 3} or {2, 3}: {1, 3} gives 23 - 3 = -20
//   row 2: d = (0, 1, 0, 1), Q = 1 -> not both 1 and 3: {2, 3} gives 21 - 3 = -18
const std::vector<cptp::Edge> kEdges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
const std::vector<double> kCosts(6, 1.0);
const std::vector<double> kProfits = {0.0, 12.0, 10.0, 11.0};
const std::vector<std::vector<double>> kRows = {
    {0.0, 1.0, 1.0, 1.0}, {0.0, 2.0, 2.0, 1.0}, {0.0, 1.0, 0.0, 1.0}};
const std::vector<double> kCaps = {3.0, 3.0, 1.0};

void fill_model(cptp::Model& model, int32_t rows) {
    model.set_graph(4, kEdges, kCosts);
    model.set_profits(kProfits);
    for (int32_t k = 0; k < rows; ++k) {
        model.add_capacity_resource(kRows[k], kCaps[k]);
    }
}

cptp::Problem make_problem(int32_t rows) {
    cptp::Problem prob;
    prob.build(4, kEdges, kCosts, kProfits,
               std::vector<std::vector<double>>(kRows.begin(), kRows.begin() + rows),
               std::vector<double>(kCaps.begin(), kCaps.begin() + rows), 0, 0);
    return prob;
}

// Every row's load of the visited nodes is within its capacity.
void require_tour_fits(const cptp::Problem& prob, const std::vector<int32_t>& tour) {
    std::vector<bool> seen(static_cast<size_t>(prob.num_nodes()), false);
    for (int32_t v : tour) {
        seen[static_cast<size_t>(v)] = true;
    }
    for (int32_t k = 0; k < prob.num_capacities(); ++k) {
        double load = 0.0;
        for (int32_t v = 0; v < prob.num_nodes(); ++v) {
            if (seen[static_cast<size_t>(v)]) {
                load += prob.demand(k, v);
            }
        }
        INFO("row " << k);
        REQUIRE(load <= prob.capacity(k) + 1e-9);
    }
}

std::filesystem::path write_temp(const std::string& name, const std::string& text) {
    auto path = std::filesystem::temp_directory_path() / name;
    std::ofstream(path) << text;
    return path;
}

}  // namespace

TEST_CASE("Multicap: Problem keeps every row and row 0 as the scalar view", "[multicap]") {
    const auto prob = make_problem(3);
    REQUIRE(prob.num_capacities() == 3);
    REQUIRE(prob.capacities() == kCaps);
    REQUIRE(prob.demand_rows() == kRows);
    REQUIRE(prob.capacity() == kCaps[0]);
    REQUIRE(prob.demand(2) == kRows[0][2]);
    REQUIRE(prob.demand(1, 2) == kRows[1][2]);
    REQUIRE(prob.demands(2) == kRows[2]);
    REQUIRE(prob.fits_alone(1));

    // A customer whose demand exceeds one row's capacity does not fit alone.
    cptp::Problem tight;
    tight.build(4, kEdges, kCosts, kProfits, {{0.0, 1.0, 1.0, 1.0}, {0.0, 1.0, 5.0, 1.0}},
                {3.0, 3.0}, 0, 0);
    REQUIRE(tight.fits_alone(1));
    REQUIRE_FALSE(tight.fits_alone(2));
}

TEST_CASE("Multicap: the optimum satisfies every row", "[multicap][model]") {
    struct Case {
        int32_t rows;
        double objective;
    };
    for (const auto& c : {Case{1, -29.0}, Case{2, -20.0}, Case{3, -18.0}}) {
        INFO("m = " << c.rows);
        cptp::Model model;
        fill_model(model, c.rows);
        model.set_depot(0);
        const auto result = model.solve(kQuiet);
        REQUIRE(result.is_optimal());
        REQUIRE_THAT(result.objective, WithinAbs(c.objective, 1e-6));
        require_tour_fits(model.problem(), result.tour);
    }
}

TEST_CASE("Multicap: Q_k = 0 is a limit, Q_k < 0 is rejected", "[multicap][model]") {
    // Row 1 has Q = 0 and only customer 1 has demand on it, so 1 is out and
    // the optimum is {2, 3}: 21 - 3 = -18 (row 0 alone would allow all three).
    cptp::Model model;
    model.set_graph(4, kEdges, kCosts);
    model.set_profits(kProfits);
    model.set_depot(0);
    model.add_capacity_resource(kRows[0], kCaps[0]);
    model.add_capacity_resource(std::vector<double>{0.0, 1.0, 0.0, 0.0}, 0.0);
    const auto result = model.solve(kQuiet);
    REQUIRE(result.is_optimal());
    REQUIRE_THAT(result.objective, WithinAbs(-18.0, 1e-6));
    require_tour_fits(model.problem(), result.tour);

    cptp::Problem bad;
    REQUIRE_THROWS_AS(
        bad.build(4, kEdges, kCosts, kProfits, {kRows[0], kRows[1]}, {3.0, -1.0}, 0, 0),
        std::invalid_argument);
}

TEST_CASE("Multicap: s-t path respects every row", "[multicap][model][path]") {
    // Path 0 -> 3: endpoints count against every row. Row 1 leaves room for
    // one of customers 1 and 2 (d = 2 each, Q - d_3 = 2); row 2 forbids 1.
    cptp::Model model;
    fill_model(model, 3);
    model.set_source(0);
    model.set_target(3);
    const auto result = model.solve(kQuiet);
    REQUIRE(result.is_optimal());
    // 0 -> 2 -> 3: cost 2, profit 10 + 11.
    REQUIRE_THAT(result.objective, WithinAbs(-19.0, 1e-6));
    require_tour_fits(model.problem(), result.tour);
}

TEST_CASE("Multicap: Residual tests and updates every row", "[multicap][heuristic]") {
    const auto prob = make_problem(3);
    cptp::heuristic::detail::Residual rem(prob);
    REQUIRE(rem.size() == 3);
    REQUIRE(rem[0] == 3.0);
    REQUIRE(rem[2] == 1.0);

    REQUIRE(rem.fits(prob, 1));
    rem.take(prob, 1);  // (2, 1, 0)
    REQUIRE(rem[1] == 1.0);
    REQUIRE(rem[2] == 0.0);
    REQUIRE_FALSE(rem.fits(prob, 3));          // row 2: d = 1 > 0
    REQUIRE_FALSE(rem.fits(prob, 2));          // row 1: d = 2 > 1
    REQUIRE(rem.fits_swap(prob, 1, 3, 1e-9));  // (2, 2, 0)
    REQUIRE(rem.at_least(0.0));
    REQUIRE_FALSE(rem.at_least(0.5));

    rem.swap(prob, 1, 3);
    REQUIRE(rem[0] == 2.0);
    REQUIRE(rem[1] == 2.0);
    REQUIRE(rem[2] == 0.0);
    rem.give(prob, 3);
    REQUIRE(rem[0] == 3.0);
    REQUIRE(rem[1] == 3.0);
    REQUIRE(rem[2] == 1.0);

    // Tour {2, 3} leaves (1, 0, 0): swapping 2 for 1 fits rows 0 and 1 but
    // not row 2 (0 + 0 - 1 < 0).
    cptp::heuristic::detail::Residual pair(prob);
    pair.take(prob, 2);
    pair.take(prob, 3);
    REQUIRE_FALSE(pair.fits_swap(prob, 2, 1, 1e-9));
}

TEST_CASE("Multicap: initial heuristic solution satisfies every row", "[multicap][heuristic]") {
    const auto prob = make_problem(3);
    const auto start = cptp::heuristic::build_initial_solution(prob, 8);
    REQUIRE(start.objective < std::numeric_limits<double>::max());
    const int32_t m = prob.num_edges();
    for (int32_t k = 0; k < prob.num_capacities(); ++k) {
        double load = 0.0;
        for (int32_t v = 0; v < prob.num_nodes(); ++v) {
            load += prob.demand(k, v) *
                    start.col_values[static_cast<size_t>(m) + static_cast<size_t>(v)];
        }
        INFO("row " << k);
        REQUIRE(load <= prob.capacity(k) + 1e-9);
    }
    REQUIRE(start.objective >= -18.0 - 1e-9);
}

TEST_CASE("Multicap: TSPLIB loader reads m capacities and m demand columns", "[multicap][io]") {
    const auto prob =
        cptp::io::load("benchmarks/instances/multicap/spprclib/m2/B-n45-k6-54-m2.sppcc");
    REQUIRE(prob.num_capacities() == 2);
    REQUIRE(prob.capacity(0) == 100.0);
    REQUIRE(prob.capacity(1) == 112.0);
    REQUIRE(prob.num_nodes() == 45);
    REQUIRE(prob.demand(0, prob.source()) == 0.0);
    REQUIRE(prob.demand(1, prob.source()) == 0.0);

    const auto bad = write_temp("cptp_multicap_bad.vrp",
                                "NAME : bad\nTYPE : CVRP\nDIMENSION : 3\n"
                                "EDGE_WEIGHT_TYPE : EUC_2D\nCAPACITY : 5 7 9\n"
                                "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
                                "DEMAND_SECTION\n1 0 0\n2 2 3\n3 1 4\n"
                                "DEPOT_SECTION\n1\n-1\nEOF\n");
    REQUIRE_THROWS_AS(cptp::io::load_tsplib(bad), std::runtime_error);
    std::filesystem::remove(bad);

    // #203: no CAPACITY is an error whatever the extension, with m demand
    // columns or none.
    const std::string open =
        "NAME : open\nTYPE : CVRP\nDIMENSION : 3\nEDGE_WEIGHT_TYPE : EUC_2D\n"
        "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n";
    const auto missing = Catch::Matchers::Message("TSPLIB: missing CAPACITY");
    for (const std::string name : {"cptp_multicap_open.vrp", "cptp_multicap_open.tsp",
                                   "cptp_multicap_open.sppcc", "cptp_multicap_open.txt"}) {
        for (const std::string tail : {"", "EOF\n", "DEMAND_SECTION\n1 0\n2 2\n3 1\nEOF\n",
                                       "DEMAND_SECTION\n1 0 0\n2 2 3\n3 1 4\nEOF\n"}) {
            INFO(name << ": " << tail);
            const auto file = write_temp(name, open + tail);
            REQUIRE_THROWS_MATCHES(cptp::io::load(file), std::runtime_error, missing);
            std::filesystem::remove(file);
        }
    }

    // Trailing text after the capacity is ignored, as it was for m = 1.
    const auto trailing = write_temp("cptp_multicap_trailing.vrp",
                                     "NAME : trailing\nTYPE : CVRP\nDIMENSION : 3\n"
                                     "EDGE_WEIGHT_TYPE : EUC_2D\nCAPACITY : 100 (vehicles)\n"
                                     "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
                                     "DEMAND_SECTION\n1 0\n2 2\n3 1\n"
                                     "DEPOT_SECTION\n1\n-1\nEOF\n");
    const auto one_row = cptp::io::load_tsplib(trailing);
    std::filesystem::remove(trailing);
    REQUIRE(one_row.num_capacities() == 1);
    REQUIRE(one_row.capacity() == 100.0);

    // A CAPACITY without a leading number is still an error.
    const auto none = write_temp("cptp_multicap_none.vrp",
                                 "NAME : none\nTYPE : CVRP\nDIMENSION : 3\n"
                                 "EDGE_WEIGHT_TYPE : EUC_2D\nCAPACITY : many\n"
                                 "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
                                 "DEPOT_SECTION\n1\n-1\nEOF\n");
    REQUIRE_THROWS_AS(cptp::io::load_tsplib(none), std::runtime_error);
    std::filesystem::remove(none);
}

TEST_CASE("Multicap: TSPLIB CAPACITY values out of range are errors", "[multicap][io]") {
    const auto load = [](const std::string& capacity) {
        const auto file = write_temp("cptp_multicap_range.vrp",
                                     "NAME : range\nTYPE : CVRP\nDIMENSION : 3\n"
                                     "EDGE_WEIGHT_TYPE : EUC_2D\nCAPACITY : " +
                                         capacity +
                                         "\nNODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
                                         "DEPOT_SECTION\n1\n-1\nEOF\n");
        try {
            auto prob = cptp::io::load_tsplib(file);
            std::filesystem::remove(file);
            return prob;
        } catch (...) {
            std::filesystem::remove(file);
            throw;
        }
    };

    // #206: the row was dropped with those after it, or cut to its first digits.
    for (const auto& [capacity, value] : std::vector<std::pair<std::string, std::string>>{
             {"3000000000", "3000000000"},
             {"100 3000000000", "3000000000"},
             {"3000000000 100", "3000000000"},
             {"2147483648", "2147483648"},
             {"+3000000000", "+3000000000"},
             {"99999999999999999999999999", "99999999999999999999999999"},
             {"1e18", "1e18"},
             {"100 1e18 (vehicles)", "1e18"},
             {"3000000000.5", "3000000000.5"},
             {"1e400", "1e400"},
             {"1E+18(vehicles)", "1E+18"},
             {"1e18f", "1e18"},
             {"1e18e5", "1e18"},
             {"0.3e30", "0.3e30"},
             {"3000000000e-5", "3000000000e-5"}}) {
        INFO(capacity);
        std::string message = R"(TSPLIB: CAPACITY value ")";
        message += value;
        message += R"(" is out of range (an integer of at most 2147483647))";
        REQUIRE_THROWS_MATCHES(load(capacity), std::runtime_error,
                               Catch::Matchers::Message(message));
    }
    for (const std::string capacity : {"-1", "100 -1", "-3000000000", "-0.5", "-1e400"}) {
        INFO(capacity);
        REQUIRE_THROWS_MATCHES(load(capacity), std::runtime_error,
                               Catch::Matchers::Message("TSPLIB: CAPACITY must be non-negative"));
    }
    for (const std::string capacity : {"", "many", "+-1", "(3000000000)"}) {
        INFO(capacity);
        REQUIRE_THROWS_MATCHES(load(capacity), std::runtime_error,
                               Catch::Matchers::Message("TSPLIB: CAPACITY has no value"));
    }

    // What is in range loads as before, the cut at a non-integer included.
    for (const auto& [capacity, expected] :
         std::vector<std::pair<std::string, std::vector<double>>>{
             {"2147483647", {2147483647.0}},
             {"+100 007", {100.0, 7.0}},
             {"0", {0.0}},
             {"100 (vehicles)", {100.0}},
             {"100 (max 3000000000)", {100.0}},
             {"100(vehicles)", {100.0}},
             {"100 200 vehicles", {100.0, 200.0}},
             {"100.5", {100.0}},
             {"1e5", {1.0}},
             {"1x", {1.0}},
             {"1e", {1.0}},
             {"1e+x", {1.0}},
             {"0xFFFFFFFFFF", {0.0}},
             {"-0", {0.0}},
             {"100\xA0"
              "200",
              {100.0}}}) {
        INFO(capacity);
        const auto prob = load(capacity);
        REQUIRE(prob.num_capacities() == static_cast<int32_t>(expected.size()));
        for (int32_t k = 0; k < prob.num_capacities(); ++k) {
            REQUIRE(prob.capacity(k) == expected[k]);
        }
    }
}

TEST_CASE("Multicap: numeric loader reads m rows", "[multicap][io]") {
    // 3 nodes, 6 arcs (one kept per edge), m = 2, then capacities, then s t.
    const auto path = write_temp("cptp_multicap.txt",
                                 "3 6 2\n"
                                 "0 0 0 0\n"
                                 "1 5 2 3\n"
                                 "2 4 1 6\n"
                                 "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n2 1 1\n"
                                 "4 7\n"
                                 "0 0\n");
    const auto prob = cptp::io::load_numeric(path);
    std::filesystem::remove(path);
    REQUIRE(prob.num_capacities() == 2);
    REQUIRE(prob.capacities() == std::vector<double>{4.0, 7.0});
    REQUIRE(prob.demands(1) == std::vector<double>{0.0, 3.0, 6.0});
    REQUIRE(prob.num_edges() == 3);

    const auto short_caps =
        write_temp("cptp_multicap_short.txt", "2 2 2\n0 0 0 0\n1 5 2 3\n0 1 1\n1 0 1\n4\n");
    REQUIRE_THROWS_AS(cptp::io::load_numeric(short_caps), std::runtime_error);
    std::filesystem::remove(short_caps);

    // With m > 1 a missing capacity line is an error, not "no limit".
    const auto no_caps =
        write_temp("cptp_multicap_nocaps.txt", "2 2 2\n0 0 0 0\n1 5 2 3\n0 1 1\n1 0 1\n");
    REQUIRE_THROWS_AS(cptp::io::load_numeric(no_caps), std::runtime_error);
    std::filesystem::remove(no_caps);

    // Truncated node lines are an error.
    const auto truncated = write_temp("cptp_multicap_truncated.txt", "3 0 2\n0 0 0 0\n1 5 2\n");
    REQUIRE_THROWS_AS(cptp::io::load_numeric(truncated), std::runtime_error);
    std::filesystem::remove(truncated);
}

namespace {

// A point where every customer is served and x(delta({1, 2, 3})) = 1 is the
// smallest cut, so {1, 2, 3} is a Gomory-Hu candidate: x01 = x03 = x13 = 0.5,
// x12 = x23 = 1 (each customer has degree 2). make_point(prob, t) scales x and
// the customers' y by t, so each customer keeps degree 2 y_i.
struct LpPoint {
    std::vector<double> x;
    std::vector<double> y{1.0, 1.0, 1.0, 1.0};
    std::unique_ptr<cptp::gomory_hu_tree> tree;
};

double point_value(int32_t u, int32_t v) {
    if ((u == 1 && v == 2) || (u == 2 && v == 3)) {
        return 1.0;
    }
    if ((u == 0 && v == 1) || (u == 0 && v == 3) || (u == 1 && v == 3)) {
        return 0.5;
    }
    return 0.0;
}

LpPoint make_point(const cptp::Problem& prob, double scale = 1.0) {
    LpPoint p;
    for (size_t i = 1; i < p.y.size(); ++i) {
        p.y[i] = scale;
    }
    const auto& g = prob.graph();
    p.x.assign(static_cast<size_t>(prob.num_edges()), 0.0);
    cptp::digraph_builder builder(prob.num_nodes());
    for (auto e : g.edges()) {
        const int32_t u = g.edge_source(e);
        const int32_t v = g.edge_target(e);
        const double xe = scale * point_value(std::min(u, v), std::max(u, v));
        if (xe > 0.0) {
            p.x[static_cast<size_t>(e)] = xe;
            builder.add_arc(u, v, xe);
            builder.add_arc(v, u, xe);
        }
    }
    auto [sg, cap] = builder.build();
    p.tree = std::make_unique<cptp::gomory_hu_tree>(sg, cap, prob.source());
    return p;
}

std::vector<cptp::sep::Cut> cuts_of(const cptp::Problem& prob, cptp::sep::Separator& separator,
                                    double scale = 1.0) {
    const auto point = make_point(prob, scale);
    const cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = point.x,
        .y_values = point.y,
        .x_offset = 0,
        .y_offset = prob.num_edges(),
        .tol = 1e-6,
        .flow_tree = point.tree.get(),
    };
    return separator.separate(ctx);
}

std::vector<cptp::sep::Cut> rci_cuts(const cptp::Problem& prob, cptp::sep::CapacityRows rows) {
    cptp::sep::RCISeparator rci(rows);
    return cuts_of(prob, rci);
}

// Row 0 loose (d = 1 each, Q = 10), row 1 tight (d = 2, 2, 1, Q = 3).
cptp::Problem make_loose_first_row() {
    cptp::Problem prob;
    prob.build(4, kEdges, kCosts, kProfits, std::vector<std::vector<double>>{kRows[0], kRows[1]},
               std::vector<double>{10.0, kCaps[1]}, 0, 0);
    return prob;
}

// Row 1 of the instance as the only row.
cptp::Problem make_single_tight_row() {
    cptp::Problem prob;
    prob.build(4, kEdges, kCosts, kProfits, std::vector<std::vector<double>>{kRows[1]},
               std::vector<double>{kCaps[1]}, 0, 0);
    return prob;
}

void require_same_cuts(const std::vector<cptp::sep::Cut>& a, const std::vector<cptp::sep::Cut>& b) {
    REQUIRE(a.size() == b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        REQUIRE(a[i].indices == b[i].indices);
        REQUIRE(a[i].values == b[i].values);
        REQUIRE(a[i].rhs == b[i].rhs);
    }
}

}  // namespace

TEST_CASE("Multicap: RCI separates from rows after the first", "[multicap][rci]") {
    using cptp::sep::CapacityRows;
    // Row 0 (d = 1 each, Q = 3) gives no RCI: no S has d(S) > Q. Row 1
    // (d = 2, 2, 1, Q = 3) cuts S = {1, 2, 3}: d(S) = 5 needs two vehicles.
    const auto one_row = make_problem(1);
    REQUIRE(rci_cuts(one_row, CapacityRows::kAll).empty());

    const auto two_rows = make_problem(2);
    REQUIRE(rci_cuts(two_rows, CapacityRows::kFirst).empty());
    const auto all = rci_cuts(two_rows, CapacityRows::kAll);
    const auto best = rci_cuts(two_rows, CapacityRows::kMostViolated);
    REQUIRE_FALSE(all.empty());
    REQUIRE_FALSE(best.empty());
    REQUIRE(best.size() <= all.size());
    for (const auto& cut : all) {
        REQUIRE(cut.violation > 1e-6);
    }
}

TEST_CASE("Multicap: with one row RCI is the same for every row option", "[multicap][rci]") {
    using cptp::sep::CapacityRows;
    // Row 1 of the instance as the only row, so RCI has cuts to give.
    const auto prob = make_single_tight_row();
    const auto all = rci_cuts(prob, CapacityRows::kAll);
    REQUIRE_FALSE(all.empty());
    for (const auto rows : {CapacityRows::kMostViolated, CapacityRows::kFirst}) {
        require_same_cuts(rci_cuts(prob, rows), all);
    }
}

namespace {

// The #169 reproducer: complete graph on 0..4, depot 0, every edge costs 1,
// profits 10 on 1 and 2. The tight row is d = (0, 19, 31, 20, 0), Q = 50,
// alone or after an all-zero row with Q = 100. The optimum is 0-1-2-0
// (20 - 3 = -17), which loads the tight row to exactly 50.
cptp::Problem make_issue169_problem(bool zero_first_row) {
    std::vector<cptp::Edge> edges;
    for (int32_t u = 0; u < 5; ++u) {
        for (int32_t v = u + 1; v < 5; ++v) {
            edges.push_back({u, v});
        }
    }
    const std::vector<double> costs(edges.size(), 1.0);
    const std::vector<double> profits = {0.0, 10.0, 10.0, 0.0, 0.0};
    const std::vector<double> tight = {0.0, 19.0, 31.0, 20.0, 0.0};
    std::vector<std::vector<double>> rows;
    std::vector<double> caps;
    if (zero_first_row) {
        rows.emplace_back(5, 0.0);
        caps.push_back(100.0);
    }
    rows.push_back(tight);
    caps.push_back(50.0);
    cptp::Problem prob;
    prob.build(5, edges, costs, profits, rows, caps, 0, 0);
    return prob;
}

// RCI's cuts at the #169 point (x04 = 2, x12 = x13 = x23 = 0.7,
// y = (1, .7, .7, .7, 1)) under the default tolerance and rows.
std::vector<cptp::sep::Cut> issue169_cuts(const cptp::Problem& prob) {
    const auto& g = prob.graph();
    std::vector<double> x(static_cast<size_t>(prob.num_edges()), 0.0);
    const std::vector<double> y = {1.0, 0.7, 0.7, 0.7, 1.0};
    cptp::digraph_builder builder(prob.num_nodes());
    for (auto e : g.edges()) {
        const int32_t u = std::min(g.edge_source(e), g.edge_target(e));
        const int32_t v = std::max(g.edge_source(e), g.edge_target(e));
        double xe = 0.0;
        if (u == 0 && v == 4) {
            xe = 2.0;
        } else if (u >= 1 && v <= 3) {
            xe = 0.7;
        }
        if (xe > 0.0) {
            x[static_cast<size_t>(e)] = xe;
            builder.add_arc(u, v, xe);
            builder.add_arc(v, u, xe);
        }
    }
    auto [sg, cap] = builder.build();
    const cptp::gomory_hu_tree tree(sg, cap, prob.source());
    const cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x,
        .y_values = y,
        .x_offset = 0,
        .y_offset = prob.num_edges(),
        .tol = cptp::sep::kDefaultFracTol,
        .flow_tree = &tree,
    };
    cptp::sep::RCISeparator rci;
    return rci.separate(ctx);
}

// Every cut holds at the tour 0-1-2-0 (x01 = x02 = x12 = 1, y0 = y1 = y2 = 1),
// and the cut on S = {1, 2, 3} keeps y1's coefficient 19/20 - 1 = -0.05.
void require_issue169_cuts_valid(const cptp::Problem& prob) {
    const auto cuts = issue169_cuts(prob);
    REQUIRE_FALSE(cuts.empty());
    const auto& g = prob.graph();
    std::vector<double> point(static_cast<size_t>(prob.num_edges() + prob.num_nodes()), 0.0);
    for (auto e : g.edges()) {
        const int32_t u = std::min(g.edge_source(e), g.edge_target(e));
        const int32_t v = std::max(g.edge_source(e), g.edge_target(e));
        if ((u == 0 && v == 1) || (u == 0 && v == 2) || (u == 1 && v == 2)) {
            point[static_cast<size_t>(e)] = 1.0;
        }
    }
    for (int32_t i : {0, 1, 2}) {
        const int32_t y_i = prob.num_edges() + i;
        point[static_cast<size_t>(y_i)] = 1.0;
    }
    const int32_t y1 = prob.num_edges() + 1;
    bool keeps_y1 = false;
    for (const auto& cut : cuts) {
        double lhs = 0.0;
        for (size_t j = 0; j < cut.indices.size(); ++j) {
            lhs += cut.values[j] * point[static_cast<size_t>(cut.indices[j])];
            if (cut.indices[j] == y1 && std::abs(cut.values[j] + 0.05) < 1e-9) {
                keeps_y1 = true;
            }
        }
        INFO("rhs " << cut.rhs << ", lhs at 0-1-2-0 " << lhs);
        REQUIRE(lhs <= cut.rhs + 1e-9);
    }
    REQUIRE(keeps_y1);
}

}  // namespace

TEST_CASE("Multicap: RCI keeps small negative coefficients on a later row (#169)",
          "[multicap][rci]") {
    const auto prob = make_issue169_problem(true);
    require_issue169_cuts_valid(prob);

    cptp::Model model;
    model.set_problem(prob);
    const auto result = model.solve(kQuiet);
    REQUIRE(result.is_optimal());
    REQUIRE_THAT(result.objective, WithinAbs(-17.0, 1e-6));
}

TEST_CASE("RCI keeps small negative coefficients on a single row (#169)", "[rci]") {
    const auto prob = make_issue169_problem(false);
    require_issue169_cuts_valid(prob);

    cptp::Model model;
    model.set_problem(prob);
    const auto result = model.solve(kQuiet);
    REQUIRE(result.is_optimal());
    REQUIRE_THAT(result.objective, WithinAbs(-17.0, 1e-6));
}

TEST_CASE("Multicap: capacity_cut_rows takes all, most_violated or first", "[multicap][rci]") {
    for (const char* value : {"all", "most_violated", "first"}) {
        cptp::Model model;
        fill_model(model, 3);
        auto options = kQuiet;
        options.emplace_back("capacity_cut_rows", value);
        const auto result = model.solve(options);
        INFO(value);
        REQUIRE(result.is_optimal());
        REQUIRE_THAT(result.objective, WithinAbs(-18.0, 1e-6));
    }
    REQUIRE_THROWS_AS(cptp::sep::parse_capacity_rows("some"), std::invalid_argument);
}

TEMPLATE_TEST_CASE("Multicap: GLM-type cuts come from rows after the first", "[multicap][glm]",
                   cptp::sep::MultistarSeparator, cptp::sep::RGLMSeparator) {
    using cptp::sep::CapacityRows;
    // At the point, S = {1, 2, 3} with x(delta(S)) = 1. Row 0 with Q = 10
    // gives no violated multistar (0.6 < 1) or RGLM (ceil(3/10) = 1); row 1
    // (d(S) = 5, Q = 3) gives both.
    const auto prob = make_loose_first_row();
    TestType first(CapacityRows::kFirst);
    TestType all(CapacityRows::kAll);
    TestType best(CapacityRows::kMostViolated);
    REQUIRE(cuts_of(prob, first).empty());
    const auto all_cuts = cuts_of(prob, all);
    REQUIRE_FALSE(all_cuts.empty());
    require_same_cuts(cuts_of(prob, best), all_cuts);  // one row violated: same cuts

    // With one row, every option gives the same cuts.
    const auto single = make_single_tight_row();
    TestType single_all(CapacityRows::kAll);
    const auto reference = cuts_of(single, single_all);
    REQUIRE_FALSE(reference.empty());
    for (const auto rows : {CapacityRows::kMostViolated, CapacityRows::kFirst}) {
        TestType other(rows);
        require_same_cuts(cuts_of(single, other), reference);
    }
}

namespace {

// The example of the #86 write-up (#105) on S = {1, 2, 3}: row 0 has
// d = 7 each and Q = 10 (rho = 2.1), row 1 has d = 3 each and Q = 10
// (rho = 0.9). At the point scaled by t = 10/21 (y_i = t, so row 0's served
// load is exactly 10 and both rows hold), row 0's cut has
// 2(3 - (1 - t) 2.1 / 0.1) < 0 on the right and row 1 has rho < 1, so
// neither row gives a violated RCI or RGLM. The surrogate row has s_i = 1
// each against 2: rho = 1.5, remainder 1, rhs 2(2 - 3(1 - t)) = 6t - 2, and
// x(delta(S)) = t, so it is violated by 6t - 2 - t = 8/21.
constexpr double kSurrogateScale = 10.0 / 21.0;

cptp::Problem make_surrogate_example() {
    cptp::Problem prob;
    prob.build(4, kEdges, kCosts, kProfits,
               std::vector<std::vector<double>>{{0.0, 7.0, 7.0, 7.0}, {0.0, 3.0, 3.0, 3.0}},
               std::vector<double>{10.0, 10.0}, 0, 0);
    return prob;
}

}  // namespace

TEMPLATE_TEST_CASE("Multicap: the surrogate row cuts where no single row does", "[multicap][rci]",
                   cptp::sep::RCISeparator, cptp::sep::RGLMSeparator) {
    using cptp::sep::CapacityRows;
    const auto prob = make_surrogate_example();
    for (const auto rows : {CapacityRows::kAll, CapacityRows::kMostViolated}) {
        TestType plain(rows);
        REQUIRE(cuts_of(prob, plain, kSurrogateScale).empty());
        TestType with_surrogate(rows, true);
        const auto cuts = cuts_of(prob, with_surrogate, kSurrogateScale);
        REQUIRE_FALSE(cuts.empty());
        double best = 0.0;
        for (const auto& cut : cuts) {
            best = std::max(best, cut.violation);
        }
        REQUIRE_THAT(best, WithinAbs(8.0 / 21.0, 1e-6));
    }

    // With one bounded row there is no surrogate: the same cuts as without.
    const auto single = make_single_tight_row();
    TestType plain(CapacityRows::kAll);
    TestType with_surrogate(CapacityRows::kAll, true);
    const auto reference = cuts_of(single, plain);
    REQUIRE_FALSE(reference.empty());
    require_same_cuts(cuts_of(single, with_surrogate), reference);
}

TEMPLATE_TEST_CASE("Multicap: under first the surrogate's cuts come next to row 0's",
                   "[multicap][rci]", cptp::sep::RCISeparator, cptp::sep::RGLMSeparator) {
    using cptp::sep::CapacityRows;
    // The example at t = 0.9: row 0 now cuts S too (by 41t - 36 for RCI) and
    // the surrogate by more (5t - 2). first keeps row 0's cuts and adds the
    // surrogate's; most_violated keeps one per candidate.
    constexpr double kScale = 0.9;
    const auto prob = make_surrogate_example();
    TestType first(CapacityRows::kFirst);
    const auto row0 = cuts_of(prob, first, kScale);
    REQUIRE_FALSE(row0.empty());
    TestType first_surrogate(CapacityRows::kFirst, true);
    const auto both = cuts_of(prob, first_surrogate, kScale);
    REQUIRE(both.size() > row0.size());
    for (const auto& cut : row0) {
        const bool kept = std::ranges::any_of(both, [&](const cptp::sep::Cut& other) {
            return other.indices == cut.indices && other.values == cut.values &&
                   other.rhs == cut.rhs;
        });
        REQUIRE(kept);
    }
    TestType best_surrogate(CapacityRows::kMostViolated, true);
    REQUIRE(cuts_of(prob, best_surrogate, kScale).size() < both.size());
}

TEST_CASE("Multicap: capacity_cut_surrogate keeps every row's optimum", "[multicap][rci]") {
    struct Case {
        int32_t rows;
        double objective;
    };
    for (const auto& c : {Case{1, -29.0}, Case{2, -20.0}, Case{3, -18.0}}) {
        for (const char* rows : {"all", "most_violated", "first"}) {
            INFO("m = " << c.rows << ", capacity_cut_rows = " << rows);
            cptp::Model model;
            fill_model(model, c.rows);
            model.set_depot(0);
            auto options = kQuiet;
            options.emplace_back("capacity_cut_surrogate", "true");
            options.emplace_back("capacity_cut_rows", rows);
            options.emplace_back("enable_rglm", "true");
            const auto result = model.solve(options);
            REQUIRE(result.is_optimal());
            REQUIRE_THAT(result.objective, WithinAbs(c.objective, 1e-6));
            require_tour_fits(model.problem(), result.tour);
        }
    }
}

TEST_CASE("Multicap: multistar_largest_side keeps every row's optimum", "[multicap][glm]") {
    struct Case {
        int32_t rows;
        double objective;
    };
    for (const auto& c : {Case{1, -29.0}, Case{2, -20.0}, Case{3, -18.0}}) {
        for (const auto& [largest, components] :
             {std::pair{"true", "false"}, std::pair{"true", "true"}, std::pair{"false", "false"}}) {
            INFO("m = " << c.rows << ", multistar_largest_side = " << largest
                        << ", multistar_side_components = " << components);
            cptp::Model model;
            fill_model(model, c.rows);
            model.set_depot(0);
            auto options = kQuiet;
            options.emplace_back("multistar_largest_side", largest);
            options.emplace_back("multistar_side_components", components);
            const auto result = model.solve(options);
            REQUIRE(result.is_optimal());
            REQUIRE_THAT(result.objective, WithinAbs(c.objective, 1e-6));
            require_tour_fits(model.problem(), result.tour);
        }
    }
}

namespace {

struct EdgeValue {
    int32_t u;
    int32_t v;
    double x;
};

// The cuts `separator` gives at the point (x on the edges listed, 0 on the
// rest; y per node), with the support graph multistar's largest side needs.
std::vector<cptp::sep::Cut> cuts_at(const cptp::Problem& prob, cptp::sep::Separator& separator,
                                    const std::vector<EdgeValue>& edge_values,
                                    const std::vector<double>& y) {
    const auto& g = prob.graph();
    std::vector<double> x(static_cast<size_t>(prob.num_edges()), 0.0);
    cptp::digraph_builder builder(prob.num_nodes());
    for (auto e : g.edges()) {
        const int32_t u = std::min(g.edge_source(e), g.edge_target(e));
        const int32_t v = std::max(g.edge_source(e), g.edge_target(e));
        for (const auto& ev : edge_values) {
            if (ev.u == u && ev.v == v && ev.x > 0.0) {
                x[static_cast<size_t>(e)] = ev.x;
                builder.add_arc(u, v, ev.x);
                builder.add_arc(v, u, ev.x);
            }
        }
    }
    auto [sg, cap] = builder.build();
    const cptp::gomory_hu_tree tree(sg, cap, prob.source());
    const cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x,
        .y_values = y,
        .x_offset = 0,
        .y_offset = prob.num_edges(),
        .tol = 1e-6,
        .flow_tree = &tree,
        .support_graph = &sg,
        .support_capacity = &cap,
    };
    return separator.separate(ctx);
}

// The #170 reproducer: depot 0 with edges {0, 1} and {0, 2} only, each
// costing 1, profits 10 and 5. Row 0 is all zero (Q = 100), row 1 is
// d = (5, 5, 3) with Q = 10. 0-1-0 uses edge {0, 1} twice and loads row 1
// to 10: optimal at 2 - 10 = -8. 0-2-0 gives -3; both customers do not fit.
cptp::Problem make_issue170_problem() {
    cptp::Problem prob;
    prob.build(3, std::vector<cptp::Edge>{{0, 1}, {0, 2}}, std::vector<double>{1.0, 1.0},
               std::vector<double>{0.0, 10.0, 5.0},
               std::vector<std::vector<double>>{{0.0, 0.0, 0.0}, {5.0, 5.0, 3.0}},
               std::vector<double>{100.0, 10.0}, 0, 0);
    return prob;
}

// The triangle on depot 0 and customers 1, 2 (every edge costs 1, profits
// 10), d = (2, 4, 4) against `capacity`.
cptp::Problem make_issue170_triangle(double capacity) {
    cptp::Problem prob;
    prob.build(3, std::vector<cptp::Edge>{{0, 1}, {0, 2}, {1, 2}},
               std::vector<double>{1.0, 1.0, 1.0}, std::vector<double>{0.0, 10.0, 10.0},
               std::vector<double>{2.0, 4.0, 4.0}, capacity, 0, 0);
    return prob;
}

}  // namespace

TEST_CASE("Multicap: GLM-type cuts keep a tour using a depot edge twice (#170)",
          "[multicap][glm]") {
    using cptp::sep::CapacityRows;
    const auto prob = make_issue170_problem();
    // 0-1-0 fits every row, so no valid cut is violated there.
    const std::vector<EdgeValue> tour = {{0, 1, 2.0}};
    const std::vector<double> y = {1.0, 1.0, 0.0};
    for (const auto rows :
         {CapacityRows::kAll, CapacityRows::kMostViolated, CapacityRows::kFirst}) {
        for (const bool largest : {false, true}) {
            INFO("rows " << static_cast<int>(rows) << ", largest side " << largest);
            cptp::sep::MultistarSeparator multistar(rows, largest);
            REQUIRE(cuts_at(prob, multistar, tour, y).empty());
        }
        cptp::sep::MultistarSeparator components(rows, true, false, true);
        REQUIRE(cuts_at(prob, components, tour, y).empty());
        for (const bool surrogate : {false, true}) {
            INFO("rows " << static_cast<int>(rows) << ", surrogate " << surrogate);
            cptp::sep::RGLMSeparator rglm(rows, surrogate);
            REQUIRE(cuts_at(prob, rglm, tour, y).empty());
        }
    }

    for (const auto& extra : std::vector<std::pair<std::string, std::string>>{
             {"multistar_largest_side", "false"},
             {"multistar_largest_side", "true"},
             {"multistar_side_components", "true"},
             {"enable_rglm", "true"},
             {"capacity_cut_surrogate", "true"},
         }) {
        INFO(extra.first << " = " << extra.second);
        cptp::Model model;
        model.set_problem(prob);
        auto options = kQuiet;
        options.push_back(extra);
        if (extra.first == "capacity_cut_surrogate") {
            options.emplace_back("enable_rglm", "true");
        }
        const auto result = model.solve(options);
        REQUIRE(result.is_optimal());
        REQUIRE_THAT(result.objective, WithinAbs(-8.0, 1e-6));
        require_tour_fits(model.problem(), result.tour);
    }
}

TEST_CASE("GLM-type cuts discount the depot's demand on a full triangle (#170)", "[glm]") {
    using cptp::sep::CapacityRows;
    const std::vector<EdgeValue> triangle = {{0, 1, 1.0}, {0, 2, 1.0}, {1, 2, 1.0}};
    const std::vector<double> y = {1.0, 1.0, 1.0};

    // Q = 10: the triangle loads exactly 10, so no cut on S = {1, 2} (the
    // largest side) or any other set is violated there.
    const auto fits = make_issue170_triangle(10.0);
    for (const bool largest : {false, true}) {
        INFO("largest side " << largest);
        cptp::sep::MultistarSeparator multistar(CapacityRows::kAll, largest);
        REQUIRE(cuts_at(fits, multistar, triangle, y).empty());
    }
    cptp::sep::RGLMSeparator rglm;
    REQUIRE(cuts_at(fits, rglm, triangle, y).empty());

    // Q = 9: the triangle does not fit, and multistar still cuts it, from
    // the capacity 7 the depot leaves.
    const auto over = make_issue170_triangle(9.0);
    for (const bool largest : {false, true}) {
        INFO("largest side " << largest);
        cptp::sep::MultistarSeparator multistar(CapacityRows::kAll, largest);
        REQUIRE_FALSE(cuts_at(over, multistar, triangle, y).empty());
    }

    // Q = 2: the depot fills the row. Neither separator builds a cut from it
    // (its weights would divide by zero).
    const auto full = make_issue170_triangle(2.0);
    const std::vector<EdgeValue> half = {{0, 1, 0.5}, {0, 2, 0.5}, {1, 2, 0.5}};
    const std::vector<double> y_half = {1.0, 0.5, 0.5};
    for (const bool largest : {false, true}) {
        cptp::sep::MultistarSeparator multistar(CapacityRows::kAll, largest);
        REQUIRE(cuts_at(full, multistar, half, y_half).empty());
    }
    REQUIRE(cuts_at(full, rglm, half, y_half).empty());

    for (const char* components : {"false", "true"}) {
        INFO("multistar_side_components = " << components);
        cptp::Model model;
        model.set_problem(fits);
        auto options = kQuiet;
        options.emplace_back("multistar_largest_side", "true");
        options.emplace_back("multistar_side_components", components);
        const auto result = model.solve(options);
        REQUIRE(result.is_optimal());
        REQUIRE_THAT(result.objective, WithinAbs(-17.0, 1e-6));
    }
}

TEST_CASE("Multicap: most_violated keeps the most violated row's multistar", "[multicap][glm]") {
    using cptp::sep::CapacityRows;
    // Both rows of make_problem(2) cut S = {1, 2, 3}: row 0 by 2 - 1 = 1,
    // row 1 by 10/3 - 1 = 7/3. all keeps both per target, most_violated row 1's.
    const auto prob = make_problem(2);
    cptp::sep::MultistarSeparator all(CapacityRows::kAll);
    cptp::sep::MultistarSeparator best(CapacityRows::kMostViolated);
    const auto all_cuts = cuts_of(prob, all);
    const auto best_cuts = cuts_of(prob, best);
    REQUIRE_FALSE(best_cuts.empty());
    REQUIRE(all_cuts.size() == 2 * best_cuts.size());
    for (const auto& cut : best_cuts) {
        REQUIRE_THAT(cut.violation, WithinAbs(7.0 / 3.0, 1e-9));
    }
}

namespace {

// The hyperplane columns of `mode` (y columns from offset 6).
constexpr int32_t kYOffset = 6;

std::vector<cptp::detail::Hyperplane> hyperplanes_of(const cptp::Problem& prob,
                                                     const std::string& mode) {
    return cptp::detail::HyperplaneCandidates(prob, kYOffset, mode).columns();
}

std::vector<std::string> names_of(const std::vector<cptp::detail::Hyperplane>& hs) {
    std::vector<std::string> names;
    names.reserve(hs.size());
    for (const auto& h : hs) {
        names.push_back(h.name);
    }
    return names;
}

}  // namespace

TEST_CASE("Multicap: demand hyperplanes come from every bounded row", "[multicap][branching]") {
    const auto prob = make_problem(2);
    // One cluster {1, 2, 3}, weighed by each row's demands. Each family on its
    // own: under "all", row 0's unit demands make cluster_0, demand and
    // cardinality one hyperplane, kept once.
    REQUIRE(names_of(hyperplanes_of(prob, "clusters")) ==
            std::vector<std::string>{"cluster_0", "cluster_0_row1"});
    const auto hs = hyperplanes_of(prob, "demand");
    REQUIRE(names_of(hs) == std::vector<std::string>{"demand", "demand_row1"});
    // Under "all" demand_row1 is cluster_0_row1 again, and the one pair is (1, 2).
    REQUIRE(names_of(hyperplanes_of(prob, "all")) ==
            std::vector<std::string>{"pair_1_2", "cluster_0", "cluster_0_row1"});
    const auto row1 =
        std::ranges::find(hs, std::string("demand_row1"), &cptp::detail::Hyperplane::name);
    REQUIRE(row1 != hs.end());
    REQUIRE(row1->indices == std::vector<int32_t>{7, 8, 9});
    REQUIRE(row1->values == std::vector<double>{2.0, 2.0, 1.0});
}

TEST_CASE("Multicap: one row keeps the one-row hyperplane names", "[multicap][branching]") {
    const auto prob = make_problem(1);
    const auto demand = hyperplanes_of(prob, "demand");
    REQUIRE(names_of(demand) == std::vector<std::string>{"demand"});
    REQUIRE(demand[0].indices == std::vector<int32_t>{7, 8, 9});
    REQUIRE(demand[0].values == std::vector<double>{1.0, 1.0, 1.0});
    REQUIRE(names_of(hyperplanes_of(prob, "clusters")) == std::vector<std::string>{"cluster_0"});
    for (const auto& name : names_of(hyperplanes_of(prob, "all"))) {
        REQUIRE_FALSE(name.contains("_row"));
    }
}

TEST_CASE("Multicap: rows with Q_k = 0 or no limit give no hyperplane", "[multicap][branching]") {
    cptp::Problem prob;
    prob.build(4, kEdges, kCosts, kProfits, {kRows[0], kRows[1], kRows[2], kRows[1]},
               {3.0, 0.0, cptp::sep::kInfiniteCapacity, 3.0}, 0, 0);
    const cptp::detail::HyperplaneCandidates gen(prob, kYOffset, "demand");
    REQUIRE(gen.rows() == std::vector<int32_t>{0, 3});
    REQUIRE(names_of(hyperplanes_of(prob, "demand")) ==
            std::vector<std::string>{"demand", "demand_row3"});
}

TEST_CASE("Multicap: labeling over all rows fixes an edge row 0 alone does not",
          "[multicap][labeling]") {
    using cptp::preprocess::LabelRows;
    // Tour from depot 0 over customers 1 (profit 5) and 2 (profit 1); edges
    // (0,1) cost 10, (0,2) and (1,2) cost 1. Row 0 (d = 1, 1; Q = 2) admits
    // both, row 1 (d = 2, 2; Q = 3) only one, and each fits alone, so demand
    // reachability fixes nothing. The best tour is empty (0), so UB = 0.
    // Row 0 reaches 1 cheaply via 2: f[1] = 2 - 6 = -4, f[2] = 0, and edge
    // (1,2) has lb = -4 + 1 + 0 = -3. Row 1 must go direct: f[1] = 10 - 5 = 5,
    // lb = 5 + 1 + 0 = 6 > 0.
    cptp::Problem prob;
    prob.build(3, std::vector<cptp::Edge>{{0, 1}, {0, 2}, {1, 2}},
               std::vector<double>{10.0, 1.0, 1.0}, std::vector<double>{0.0, 5.0, 1.0},
               std::vector<std::vector<double>>{{0.0, 1.0, 1.0}, {0.0, 2.0, 2.0}},
               std::vector<double>{2.0, 3.0}, 0, 0);
    const auto first = cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kFirst);
    const auto all = cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kAll);
    REQUIRE_THAT(first[1], WithinAbs(-4.0, 1e-9));
    REQUIRE_THAT(all[1], WithinAbs(5.0, 1e-9));
    for (int32_t v = 0; v < prob.num_nodes(); ++v) {
        REQUIRE(all[v] >= first[v]);
    }
    const double depot_profit = prob.profit(0);
    const auto elim_first =
        cptp::preprocess::edge_elimination(prob, first, first, 0.0, depot_profit);
    const auto elim_all = cptp::preprocess::edge_elimination(prob, all, all, 0.0, depot_profit);
    constexpr int32_t kEdge12 = 2;
    REQUIRE_FALSE(elim_first[kEdge12]);
    REQUIRE(elim_all[kEdge12]);
}

TEST_CASE("Multicap: with one row the labeling is the same for both row options",
          "[multicap][labeling]") {
    using cptp::preprocess::LabelRows;
    const auto prob = make_problem(1);
    for (int32_t root = 0; root < prob.num_nodes(); ++root) {
        REQUIRE(cptp::preprocess::labeling_from(prob, root, 0, LabelRows::kAll) ==
                cptp::preprocess::labeling_from(prob, root, 0, LabelRows::kFirst));
    }
}

TEST_CASE("Multicap: a zero-demand negative cycle skips its row and terminates",
          "[multicap][labeling]") {
    using cptp::preprocess::LabelRows;
    // kRows[2] gives node 2 zero demand at profit 10: the walk 0-2-0 costs
    // 2 - 10 = -8 and adds no demand, so row 2's labeling never ends. With
    // no budget (0) it must still return, as row 2 skipped: rows 0 and 1.
    const auto prob = make_problem(3);
    const auto rows01 = make_problem(2);
    REQUIRE(cptp::preprocess::has_zero_demand_negative_cycle(prob, 2, prob.edge_costs(),
                                                             prob.profits()));
    REQUIRE_FALSE(cptp::preprocess::has_zero_demand_negative_cycle(prob, 0, prob.edge_costs(),
                                                                   prob.profits()));
    REQUIRE(cptp::preprocess::labeling_row(prob, 0, 2, prob.edge_costs(), prob.profits()).empty());
    const auto all = cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kAll);
    REQUIRE_FALSE(all.empty());
    REQUIRE(all == cptp::preprocess::labeling_from(rows01, 0, 0, LabelRows::kAll));
}

TEST_CASE("Multicap: negative demands are rejected, a looping row 0 eliminates nothing",
          "[multicap][labeling]") {
    cptp::Problem bad;
    REQUIRE_THROWS_AS(bad.build(4, kEdges, kCosts, kProfits,
                                std::vector<std::vector<double>>{{0.0, 1.0, -1.0, 1.0}},
                                std::vector<double>{3.0}, 0, 0),
                      std::invalid_argument);
    // kRows[2] as row 0: the zero-demand walk 0-2-0 costs -8, so there are
    // no labeling bounds and the self-contained elimination fixes no edge.
    cptp::Problem loop;
    loop.build(4, kEdges, kCosts, kProfits, std::vector<std::vector<double>>{kRows[2]},
               std::vector<double>{kCaps[2]}, 0, 0);
    REQUIRE(cptp::preprocess::labeling_from(loop, 0).empty());
    const auto elim = cptp::preprocess::edge_elimination(loop, 0.0);
    REQUIRE(std::ranges::none_of(elim, [](bool b) { return b; }));
}

TEST_CASE("Multicap: Model and loaders reject a negative demand", "[multicap][io]") {
    // #95: with d = (0, 3, -2) and Q = 1 the heuristic took {1, 2} (load 1)
    // while the LP row 3 y_1 <= 1 forbade it. No path admits such a row.
    const auto negative = Catch::Matchers::Message("demands must be non-negative");
    cptp::Model model;
    model.set_graph(3, std::vector<cptp::Edge>{{0, 1}, {0, 2}, {1, 2}},
                    std::vector<double>{1.0, 1.0, 1.0});
    model.set_profits(std::vector<double>{0.0, 10.0, 10.0});
    model.set_depot(0);
    model.add_capacity_resource(std::vector<double>{0.0, 3.0, -2.0}, 1.0);
    REQUIRE_THROWS_MATCHES(model.solve(kQuiet), std::invalid_argument, negative);

    const auto tsplib = write_temp("cptp_multicap_negative.vrp",
                                   "NAME : negative\nTYPE : CVRP\nDIMENSION : 3\n"
                                   "EDGE_WEIGHT_TYPE : EUC_2D\nCAPACITY : 1\n"
                                   "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
                                   "DEMAND_SECTION\n1 0\n2 3\n3 -2\n"
                                   "DEPOT_SECTION\n1\n-1\nEOF\n");
    REQUIRE_THROWS_MATCHES(cptp::io::load_tsplib(tsplib), std::invalid_argument, negative);
    std::filesystem::remove(tsplib);

    // The loader zeroes the depot's demand, but not a negative one.
    const auto depot = write_temp("cptp_multicap_negative_depot.vrp",
                                  "NAME : depot\nTYPE : CVRP\nDIMENSION : 3\n"
                                  "EDGE_WEIGHT_TYPE : EUC_2D\nCAPACITY : 1\n"
                                  "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
                                  "DEMAND_SECTION\n1 -5\n2 1\n3 1\n"
                                  "DEPOT_SECTION\n1\n-1\nEOF\n");
    REQUIRE_THROWS_MATCHES(cptp::io::load_tsplib(depot), std::invalid_argument, negative);
    std::filesystem::remove(depot);

    // The numeric layout of the m = 2 test above, with d^1_2 = -1.
    const auto numeric = write_temp("cptp_multicap_negative.txt",
                                    "3 6 2\n"
                                    "0 0 0 0\n"
                                    "1 5 2 3\n"
                                    "2 4 1 -1\n"
                                    "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n2 1 1\n"
                                    "4 7\n"
                                    "0 0\n");
    REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(numeric), std::invalid_argument, negative);
    std::filesystem::remove(numeric);
}

TEST_CASE("Problem::build and the TSPLIB loader reject a source/target out of range", "[io]") {
    // #124: DEPOT_SECTION 5 with DIMENSION 3 stored source = target = 4.
    const auto range = Catch::Matchers::Message("source and target must be in [0, num_nodes)");
    const auto rows = std::vector<std::vector<double>>{kRows[0]};
    const auto caps = std::vector<double>{kCaps[0]};
    for (const auto& [s, t] :
         {std::pair{4, 4}, std::pair{0, 4}, std::pair{4, 0}, std::pair{-1, 0}, std::pair{0, -1}}) {
        INFO("source " << s << ", target " << t);
        cptp::Problem bad;
        REQUIRE_THROWS_MATCHES(bad.build(4, kEdges, kCosts, kProfits, rows, caps, s, t),
                               std::invalid_argument, range);
    }
    cptp::Problem path;
    path.build(4, kEdges, kCosts, kProfits, rows, caps, 0, 3);
    REQUIRE(path.target() == 3);

    const auto tsplib = write_temp("cptp_depot_out_of_range.vrp",
                                   "NAME : depot\nTYPE : CVRP\nDIMENSION : 3\n"
                                   "EDGE_WEIGHT_TYPE : EUC_2D\nCAPACITY : 1\n"
                                   "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
                                   "DEMAND_SECTION\n1 0\n2 1\n3 1\n"
                                   "DEPOT_SECTION\n5\n-1\nEOF\n");
    REQUIRE_THROWS_MATCHES(cptp::io::load_tsplib(tsplib), std::invalid_argument, range);
    std::filesystem::remove(tsplib);
}

TEST_CASE("The TSPLIB loader rejects a DEPOT_SECTION id below 1", "[io]") {
    // #126: ids 0 and -3 were skipped, leaving the depot at node 0.
    const auto below = Catch::Matchers::Message("TSPLIB: DEPOT_SECTION id must be at least 1");
    for (const int id : {0, -3}) {
        INFO("depot id " << id);
        const auto path = write_temp("cptp_depot_below_one.vrp",
                                     "NAME : depot\nTYPE : CVRP\nDIMENSION : 3\n"
                                     "EDGE_WEIGHT_TYPE : EUC_2D\nCAPACITY : 1\n"
                                     "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
                                     "DEMAND_SECTION\n1 0\n2 1\n3 1\n"
                                     "DEPOT_SECTION\n" +
                                         std::to_string(id) + "\n-1\nEOF\n");
        REQUIRE_THROWS_MATCHES(cptp::io::load_tsplib(path), std::runtime_error, below);
        std::filesystem::remove(path);
    }
}

TEST_CASE("The TSPLIB loader rejects a DEPOT_SECTION line that is not an int", "[io]") {
    // #129: an id that failed to parse was skipped, leaving the depot at node 0.
    const std::string head =
        "NAME : depot\nTYPE : CVRP\nDIMENSION : 3\n"
        "EDGE_WEIGHT_TYPE : EUC_2D\nCAPACITY : 1\n"
        "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n"
        "DEMAND_SECTION\n1 0\n2 1\n3 1\n"
        "DEPOT_SECTION\n";
    for (const std::string id : {"abc", "99999999999", "1.5", "2x", "30 40"}) {
        INFO("depot line " << id);
        const auto path = write_temp("cptp_depot_not_int.vrp", head + id + "\n-1\nEOF\n");
        REQUIRE_THROWS_MATCHES(
            cptp::io::load_tsplib(path), std::runtime_error,
            Catch::Matchers::Message("TSPLIB: DEPOT_SECTION line \"" + id + "\" is not an int id"));
        std::filesystem::remove(path);
    }

    // The section ends at -1: an unknown section after it is not read as ids.
    const auto after = write_temp("cptp_depot_then_display.vrp",
                                  head + "2\n-1\nDISPLAY_DATA_SECTION\n1 0 0\n2 1 0\n3 0 1\nEOF\n");
    const auto prob = cptp::io::load_tsplib(after);
    std::filesystem::remove(after);
    REQUIRE(prob.source() == 1);
    REQUIRE(prob.target() == 1);
}

TEST_CASE("The TSPLIB loader sizes nothing by DIMENSION before its data", "[io]") {
    // #134: DIMENSION 200000 with no data allocated a 200000^2 matrix, and a
    // short FULL_MATRIX section was read out of bounds.
    const auto rejects = [](const std::string& name, const std::string& text,
                            const std::string& message) {
        INFO(name);
        const auto path = write_temp(name, text);
        REQUIRE_THROWS_MATCHES(cptp::io::load_tsplib(path), std::runtime_error,
                               Catch::Matchers::Message(message));
        std::filesystem::remove(path);
    };
    const std::string head = "NAME : t\nTYPE : CVRP\n";
    const std::string coords = "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n";
    rejects("cptp_tsplib_huge_no_data.vrp", head + "DIMENSION : 200000\nEOF\n",
            "TSPLIB: no EDGE_WEIGHT_SECTION or NODE_COORD_SECTION");
    rejects("cptp_tsplib_huge_coords.vrp", head + "DIMENSION : 200000\n" + coords + "EOF\n",
            "TSPLIB: NODE_COORD_SECTION has 3 nodes, DIMENSION is 200000");
    rejects("cptp_tsplib_max_coords.vrp", head + "DIMENSION : 2147483647\n" + coords + "EOF\n",
            "TSPLIB: NODE_COORD_SECTION has 3 nodes, DIMENSION is 2147483647");
    rejects("cptp_tsplib_short_coords.vrp", head + "DIMENSION : 4\n" + coords + "EOF\n",
            "TSPLIB: NODE_COORD_SECTION has 3 nodes, DIMENSION is 4");

    const std::string full = head + "DIMENSION : 3\nCAPACITY : 1\nEDGE_WEIGHT_TYPE : EXPLICIT\n";
    rejects("cptp_tsplib_short_full.vrp",
            full + "EDGE_WEIGHT_FORMAT : FULL_MATRIX\nEDGE_WEIGHT_SECTION\n0 1 2\n1 0 3\nEOF\n",
            "TSPLIB: EDGE_WEIGHT_SECTION has 6 weights, FULL_MATRIX with DIMENSION 3 needs 9");
    rejects("cptp_tsplib_short_default_full.vrp", full + "EDGE_WEIGHT_SECTION\n0 1 2\nEOF\n",
            "TSPLIB: EDGE_WEIGHT_SECTION has 3 weights, FULL_MATRIX with DIMENSION 3 needs 9");
    rejects("cptp_tsplib_huge_full.vrp",
            head + "DIMENSION : 2147483647\nEDGE_WEIGHT_SECTION\n0 1 2\nEOF\n",
            "TSPLIB: EDGE_WEIGHT_SECTION has 3 weights, FULL_MATRIX with DIMENSION 2147483647 "
            "needs 4611686014132420609");
    rejects("cptp_tsplib_short_lower.vrp",
            full + "EDGE_WEIGHT_FORMAT : LOWER_DIAG_ROW\nEDGE_WEIGHT_SECTION\n0\n1 0\n2 3\nEOF\n",
            "TSPLIB: EDGE_WEIGHT_SECTION has 5 weights, LOWER_DIAG_ROW with DIMENSION 3 needs 6");
    rejects("cptp_tsplib_upper_row.vrp",
            full + "EDGE_WEIGHT_FORMAT : UPPER_ROW\nEDGE_WEIGHT_SECTION\n1 2\n3\nEOF\n",
            "TSPLIB: EDGE_WEIGHT_FORMAT UPPER_ROW is not supported");
    rejects("cptp_tsplib_short_node_weights.vrp",
            head + "DIMENSION : 3\n" + coords + "NODE_WEIGHT_SECTION\n0 -1\nEOF\n",
            "TSPLIB: NODE_WEIGHT_SECTION has 2 values, DIMENSION is 3");
    rejects("cptp_tsplib_short_profits.vrp",
            head + "DIMENSION : 3\n" + coords + "PROFIT_SECTION\n1 0\n2 5\nEOF\n",
            "TSPLIB: PROFIT_SECTION has 2 values, DIMENSION is 3");

    // An unknown section ends the one before it: its data does not make up
    // a short section, and a section with too many entries is an error too.
    const std::string display = "DISPLAY_DATA_SECTION\n1 0 0\n2 1 0\n3 0 1\n";
    rejects("cptp_tsplib_short_full_display.vrp",
            full + "EDGE_WEIGHT_SECTION\n0 1 2\n1 0 3\n" + display + "EOF\n",
            "TSPLIB: EDGE_WEIGHT_SECTION has 6 weights, FULL_MATRIX with DIMENSION 3 needs 9");
    rejects("cptp_tsplib_short_coords_display.vrp",
            head + "DIMENSION : 3\nNODE_COORD_SECTION\n1 0 0\n2 1 0\n" + display + "EOF\n",
            "TSPLIB: NODE_COORD_SECTION has 2 nodes, DIMENSION is 3");
    rejects("cptp_tsplib_long_full.vrp",
            full + "EDGE_WEIGHT_SECTION\n0 1 2\n1 0 3\n2 3 0\n4\nEOF\n",
            "TSPLIB: EDGE_WEIGHT_SECTION has 10 weights, FULL_MATRIX with DIMENSION 3 needs 9");
    rejects("cptp_tsplib_long_coords.vrp", head + "DIMENSION : 2\n" + coords + "EOF\n",
            "TSPLIB: NODE_COORD_SECTION has 3 nodes, DIMENSION is 2");

    // A full section loads, and an unknown section after it is not read.
    const auto ok = write_temp("cptp_tsplib_full_ok.vrp",
                               full +
                                   "EDGE_WEIGHT_SECTION\n0 1 2\n1 0 3\n2 3 0\n"
                                   "DISPLAY_DATA_SECTION\n1 0 0\n2 1 0\n3 0 1\nEOF\n");
    const auto prob = cptp::io::load_tsplib(ok);
    std::filesystem::remove(ok);
    REQUIRE(prob.num_nodes() == 3);
    REQUIRE(prob.edge_costs() == std::vector<double>{1.0, 2.0, 3.0});
    const auto lower =
        write_temp("cptp_tsplib_lower_ok.vrp", full +
                                                   "EDGE_WEIGHT_FORMAT : LOWER_DIAG_ROW\n"
                                                   "EDGE_WEIGHT_SECTION\n0\n1 0\n2 3 0\nEOF\n");
    const auto lower_prob = cptp::io::load_tsplib(lower);
    std::filesystem::remove(lower);
    REQUIRE(lower_prob.edge_costs() == std::vector<double>{1.0, 2.0, 3.0});
    // LOWER_ROW has no diagonal: n(n-1)/2 weights (#142).
    const auto lower_row =
        write_temp("cptp_tsplib_lower_row_ok.vrp", full +
                                                       "EDGE_WEIGHT_FORMAT : LOWER_ROW\n"
                                                       "EDGE_WEIGHT_SECTION\n1\n2 3\nEOF\n");
    const auto lower_row_prob = cptp::io::load_tsplib(lower_row);
    std::filesystem::remove(lower_row);
    REQUIRE(lower_row_prob.edge_costs() == std::vector<double>{1.0, 2.0, 3.0});
    rejects("cptp_tsplib_short_lower_row.vrp",
            full + "EDGE_WEIGHT_FORMAT : LOWER_ROW\nEDGE_WEIGHT_SECTION\n1 2\nEOF\n",
            "TSPLIB: EDGE_WEIGHT_SECTION has 2 weights, LOWER_ROW with DIMENSION 3 needs 3");
}

TEST_CASE("The TSPLIB loader reads keyword lines inside and after any data section", "[io]") {
    // #200: a "CAPACITY : 7" that followed a data section was dropped, so the
    // file loaded with no capacity limit.
    const auto load = [](const std::string& text) {
        const auto path = write_temp("cptp_tsplib_keyword.vrp", text);
        const auto prob = cptp::io::load_tsplib(path);
        std::filesystem::remove(path);
        return prob;
    };
    const std::string head = "NAME : t\nTYPE : CVRP\n";
    const std::string dim = "DIMENSION : 3\n";
    const std::string cap = "CAPACITY : 7\n";
    const std::string coords = "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n";
    const std::string full = "EDGE_WEIGHT_SECTION\n0 1 2\n1 0 3\n2 3 0\n";
    const std::string demand = "DEMAND_SECTION\n1 0\n2 2\n3 1\n";
    const std::string node_weight = "NODE_WEIGHT_SECTION\n0 -5 -4\n";
    const std::string profit = "PROFIT_SECTION\n1 0\n2 5\n3 4\n";
    const std::string depot = "DEPOT_SECTION\n2\n-1\n";

    // CAPACITY directly after each section in turn, the rest of the file after it.
    const std::vector<std::vector<std::string>> orders = {
        {coords, demand, profit, depot},
        {full, demand, profit, depot},
        {demand, coords, node_weight, depot},
        {node_weight, full, demand, depot},
        {profit, full, demand, depot},
        {depot, full, demand, profit},
        {"DISPLAY_DATA_SECTION\n1 0 0\n", full, demand, profit, depot},
    };
    for (const auto& order : orders) {
        std::string text = head;
        text.append(dim).append(order.front()).append(cap);
        for (size_t i = 1; i < order.size(); ++i) {
            text += order[i];
        }
        INFO(text);
        const auto prob = load(text + "EOF\n");
        REQUIRE(prob.num_capacities() == 1);
        REQUIRE(prob.capacity() == 7.0);
        REQUIRE(prob.source() == 1);
        REQUIRE(prob.profit(1) == 5.0);
        REQUIRE(prob.demand(0, 2) == 1.0);
    }

    // Inside a section the keyword does not end it: the lines after it are
    // still its data, and m capacities are read there too.
    const auto inside = load(head + dim + full + "DEMAND_SECTION\n1 0 0\n" +
                             "CAPACITY : 7 9\n2 2 3\n3 1 4\n" + depot + "EOF\n");
    REQUIRE(inside.num_capacities() == 2);
    REQUIRE(inside.capacity(1) == 9.0);
    REQUIRE(inside.demand(1, 2) == 4.0);

    // Within each section that the CAPACITY does not follow directly above:
    // node weights before their n values, and a depot id before its -1.
    const auto weights = load(head + dim + full + demand + "NODE_WEIGHT_SECTION\n0 -5\n" + cap +
                              "-4\n" + "DEPOT_SECTION\n" + cap + "2\n-1\nEOF\n");
    REQUIRE(weights.capacity() == 7.0);
    REQUIRE(weights.profit(2) == 4.0);
    REQUIRE(weights.source() == 1);

    // EDGE_WEIGHT_FORMAT after the weights it formats, and DIMENSION last.
    const auto lower = load(head + "EDGE_WEIGHT_SECTION\n1\n2 3\n" +
                            "EDGE_WEIGHT_FORMAT : LOWER_ROW\nCAPACITY : 7\nDIMENSION : 3\nEOF\n");
    REQUIRE(lower.edge_costs() == std::vector<double>{1.0, 2.0, 3.0});

    // A line whose key is not a TSPLIB keyword is still its section's.
    const auto rejects = [](const std::string& text, const std::string& message) {
        INFO(text);
        const auto path = write_temp("cptp_tsplib_keyword_bad.vrp", text);
        REQUIRE_THROWS_MATCHES(cptp::io::load_tsplib(path), std::runtime_error,
                               Catch::Matchers::Message(message));
        std::filesystem::remove(path);
    };
    const std::string depot_head = head + dim + coords + "DEPOT_SECTION\n";
    rejects(depot_head + "2 : 1\n-1\nEOF\n",
            R"(TSPLIB: DEPOT_SECTION line "2 : 1" is not an int id)");
    rejects(depot_head + "DEPOT : 2\n-1\nEOF\n",
            R"(TSPLIB: DEPOT_SECTION line "DEPOT : 2" is not an int id)");

    // So is any line with a colon from which its section reads nothing: each
    // "id : value" of a whole section was dropped, leaving every value 0.
    for (const std::string section : {"DEMAND", "PROFIT", "NODE_COORD"}) {
        std::string text = head;
        text.append(dim).append(cap).append(coords);
        text.append(section).append("_SECTION\n1 : 0\n2 : 2\n3 : 1\nEOF\n");
        rejects(text, R"(TSPLIB: line "1 : 0" is not a keyword or data)");
    }
    for (const std::string section : {"DEMAND", "NODE_WEIGHT", "EDGE_WEIGHT"}) {
        std::string text = head;
        text.append(dim).append(coords);
        text.append(section).append("_SECTION\ncapacity : 7\nEOF\n");
        rejects(text, R"(TSPLIB: line "capacity : 7" is not a keyword or data)");
    }

    // #202: a keyword the loader uses without its colon is an error anywhere.
    for (const std::string line : {"CAPACITY 7", "CAPACITY=7", "CAPACITY 7 (x: y)"}) {
        const std::string message = R"(TSPLIB: line ")" + line + R"(" is not "CAPACITY : value")";
        std::string before = head + dim;  // in the header, then in the coordinates
        before.append(line).append("\n").append(coords).append("EOF\n");
        std::string inside_coords = head + dim;
        inside_coords.append(coords).append(line).append("\nEOF\n");
        rejects(before, message);
        rejects(inside_coords, message);
    }
    rejects(head + "DIMENSION 3\n" + coords + "EOF\n",
            R"(TSPLIB: line "DIMENSION 3" is not "DIMENSION : value")");
    rejects("NAME t\n" + dim + coords + "EOF\n", R"(TSPLIB: line "NAME t" is not "NAME : value")");
    rejects(head + dim + "EDGE_WEIGHT_FORMAT LOWER_ROW\n" + coords + "EOF\n",
            R"(TSPLIB: line "EDGE_WEIGHT_FORMAT LOWER_ROW" is not "EDGE_WEIGHT_FORMAT : value")");
    REQUIRE(load(head + "COMMENT : CAPACITY 7\n" + dim + cap + coords + "EOF\n").capacity() == 7.0);

    // #202: a section name may carry a colon, but nothing after it.
    const auto colon = load(head + dim + cap + "EDGE_WEIGHT_SECTION :\n0 1 2\n1 0 3\n2 3 0\n" +
                            "DEPOT_SECTION:\n2\n-1\nDEMAND_SECTION :\n1 0\n2 2\n3 1\nEOF\n");
    REQUIRE(colon.source() == 1);
    REQUIRE(colon.demand(0, 2) == 1.0);

    // #204: text after it without a colon left its data unread, every demand 0.
    for (const std::string text : {" : 1 0", " (id d)", " 1 0", "=1 0", " (id: d)", " ::"}) {
        for (const std::string section :
             {"DEMAND", "NODE_COORD", "DEPOT", "EDGE_WEIGHT", "NODE_WEIGHT", "PROFIT", "OTHER"}) {
            std::string section_line = section;
            section_line.append("_SECTION").append(text);
            std::string file = head;
            file.append(dim)
                .append(cap)
                .append(coords)
                .append(section_line)
                .append("\n1 0\n2 2\n3 1\nEOF\n");
            std::string message = R"(TSPLIB: section line ")";
            message.append(section_line).append(R"(" has text after its name)");
            rejects(file, message);
        }
    }
    REQUIRE(load(head + "COMMENT : DEMAND_SECTION (id d)\n" + dim + cap + coords + demand + "EOF\n")
                .demand(0, 1) == 2.0);

    // #204: a section without ids read "id : value" up to its colon, so the ids
    // loaded as the node weights, and as LOWER_ROW's three edge weights.
    rejects(head + dim + cap + coords + "NODE_WEIGHT_SECTION\n1 : 0\n2 : -5\n3 : -4\nEOF\n",
            R"(TSPLIB: line "1 : 0" is not a keyword or data)");
    rejects(head + dim + cap + coords + "NODE_WEIGHT_SECTION\n0 -5\n-4 : 3\nEOF\n",
            R"(TSPLIB: line "-4 : 3" is not a keyword or data)");
    rejects(head + dim + cap + "EDGE_WEIGHT_FORMAT : LOWER_ROW\n" +
                "EDGE_WEIGHT_SECTION\n1 : 5\n2 : 6\n3 : 7\nEOF\n",
            R"(TSPLIB: line "1 : 5" is not a keyword or data)");
}

namespace {

// The file's name is this process's own: ctest runs the cases that share this
// helper in parallel processes, also from two worktrees.
cptp::Problem load_text(const std::string& text, const std::string& extension = ".vrp") {
    static const std::string kStem = "cptp_tsplib_text_" + std::to_string(std::random_device{}()) +
                                     "_" + std::to_string(std::random_device{}());
    const auto path = write_temp(kStem + extension, text);
    try {
        auto prob = cptp::io::load(path);
        std::filesystem::remove(path);
        return prob;
    } catch (...) {
        std::filesystem::remove(path);
        throw;
    }
}

void rejects_text(const std::string& text, const std::string& message) {
    INFO(text);
    REQUIRE_THROWS_MATCHES(load_text(text), std::runtime_error,
                           Catch::Matchers::Message("TSPLIB: " + message));
}

const std::string kTsplibHead = "NAME : t\nTYPE : CVRP\nDIMENSION : 3\nCAPACITY : 7\n";
const std::string kTsplibCoords = "NODE_COORD_SECTION\n1 0 0\n2 1 0\n3 0 1\n";
const std::string kTsplibDemand = "DEMAND_SECTION\n1 0\n2 2\n3 1\n";

}  // namespace

TEST_CASE("The TSPLIB loader rejects a data line it does not read to its end", "[io]") {
    // #207: what a line's read left of it was dropped. "1, 0" loaded the ids as
    // node weights, and as LOWER_ROW's edge weights, and every demand 0.
    const auto rejects_line = [](const std::string& section, const std::string& line) {
        rejects_text(kTsplibHead + "EDGE_WEIGHT_FORMAT : LOWER_ROW\n" + section + "_SECTION\n" +
                         line + "\n2 2\n3 1\nEOF\n",
                     "line \"" + line + "\" is not a keyword or data");
    };
    // Separators, the full-width colon (U+FF1A) and no-break spaces included.
    for (const std::string sep : {",", "=", ")", "|", ";", "\xEF\xBC\x9A", "\xC2\xA0", "\xA0"}) {
        for (const std::string section :
             {"NODE_WEIGHT", "EDGE_WEIGHT", "DEMAND", "PROFIT", "NODE_COORD"}) {
            rejects_line(section, "1" + sep + " 0");
            rejects_line(section, "1 " + sep + " 0");
            rejects_line(section, "1 0" + sep);
        }
    }
    for (const std::string section : {"NODE_WEIGHT", "EDGE_WEIGHT", "DEMAND", "PROFIT"}) {
        for (const std::string line : {"# weights", "x", "1 0 # x", "1 0x1", "1 1e", "1 1e400",
                                       "1 nan", "1 inf", "1 .", "1 -", "1 +-1", "1 0 demand"}) {
            rejects_line(section, line);
        }
    }
    // An id is an int, and NODE_COORD_SECTION and PROFIT_SECTION have nothing
    // after their values.
    for (const std::string line : {"1", "1.0 5", "1e0 5", "99999999999 5", "x 5"}) {
        rejects_line("DEMAND", line);
        rejects_line("PROFIT", line);
    }
    for (const std::string line : {"1", "1 0", "1.5 0 0", "1 0 0 0 0", "1 0 0 x"}) {
        rejects_line("NODE_COORD", line);
    }
    rejects_line("PROFIT", "1 5 6");

    // Every form of a decimal number is read.
    const auto prob =
        load_text(kTsplibHead + kTsplibCoords + "DEMAND_SECTION\n1\t0\r\n+2  +2.0\n 3 1e0 \n" +
                  "NODE_WEIGHT_SECTION\n-0 -5.\n-.4E+1\nEOF\n");
    REQUIRE(prob.demands() == std::vector<double>{0.0, 2.0, 1.0});
    REQUIRE(prob.profits() == std::vector<double>{0.0, 5.0, 4.0});
}

TEST_CASE("The loaders read a number too small for a normal double", "[io]") {
    // #208: libc++'s operator>> fails on it, libstdc++'s does not.
    const auto tsplib = load_text(kTsplibHead + kTsplibCoords + kTsplibDemand +
                                  "PROFIT_SECTION\n1 0\n2 1e-320\n3 -1e-400\nEOF\n");
    REQUIRE(tsplib.profits() == std::vector<double>{0.0, 1e-320, 0.0});
    // Whatever the number's length.
    const auto tsplib_long =
        load_text(kTsplibHead + kTsplibCoords + kTsplibDemand + "PROFIT_SECTION\n1 0\n2 1." +
                  std::string(34, '0') + "e-320\n3 0." + std::string(330, '0') + "1\nEOF\n");
    REQUIRE(tsplib_long.profits() == std::vector<double>{0.0, 1e-320, 0.0});
    // In the numeric format: a profit, an arc's cost and a capacity.
    const auto numeric = load_text("2 1\n0 0 0\n1 1e-320 1\n0 1 1e-400\n1e-320\n", ".txt");
    REQUIRE(numeric.profits() == std::vector<double>{0.0, 1e-320});
    REQUIRE(numeric.capacities() == std::vector<double>{1e-320});
    REQUIRE(numeric.edge_costs() == std::vector<double>{0.0});
    const std::string head = kTsplibHead + kTsplibCoords + kTsplibDemand + "PROFIT_SECTION\n1 0\n";
    for (const std::string bad : {"1e-400x", ".", "-", ".e-400", "e-400", "1e400"}) {
        const std::string line = "2 " + bad;
        rejects_text(head + line + "\n3 0\nEOF\n",
                     "line \"" + line + "\" is not a keyword or data");
    }
}

TEST_CASE("The TSPLIB loader reads DEPOT_SECTION ids in the classic locale", "[io]") {
    // #208: with a host's "." as the thousands separator, "1.000" was id 1000.
    struct DotGroups : std::numpunct<char> {
        [[nodiscard]] char do_thousands_sep() const override { return '.'; }
        [[nodiscard]] std::string do_grouping() const override { return "\3"; }
    };
    struct RestoreLocale {
        std::locale previous;
        ~RestoreLocale() { std::locale::global(previous); }
    } const restore{std::locale::global(std::locale(std::locale::classic(), new DotGroups))};
    rejects_text(kTsplibHead + kTsplibCoords + kTsplibDemand + "DEPOT_SECTION\n1.000\n-1\nEOF\n",
                 "DEPOT_SECTION line \"1.000\" is not an int id");
}

TEST_CASE("The TSPLIB loader rejects a section line it does not recognise", "[io]") {
    // #207: the section was not started, so its data was dropped, and every
    // demand was 0. Where no section is open, its data is an error too.
    const std::string data = "1 0\n2 2\n3 1\n";
    const std::string node_weight = "NODE_WEIGHT_SECTION\n0 -5 -4\n";
    const std::vector<std::string> before = {
        "",
        kTsplibCoords,
        kTsplibCoords + "DISPLAY_DATA_SECTION\n1 0 0\n",
        kTsplibCoords + node_weight,
        kTsplibCoords + "DEPOT_SECTION\n1\n-1\n",
    };
    for (const std::string line : {"# DEMAND_SECTION",
                                   "BEGIN DEMAND_SECTION",
                                   "COMMENT see DEMAND_SECTION",
                                   "demand_section",
                                   "DEMAND SECTION",
                                   "DEMAND-SECTION",
                                   "DEMAND_SECTIONS",
                                   "DEMAND_SECTION2",
                                   "DEMAND_SECTION_x",
                                   "DEMAND_SECTIONx",
                                   "\xEF\xBB\xBF DEMAND_SECTION",
                                   "\xC2\xA0 DEMAND_SECTION",
                                   "DEMAND\xC2\xA0SECTION",
                                   "DEMAMD_SECTION",
                                   "DEMANDS",
                                   "DEMANDSECTION",
                                   "Demand_SECTION",
                                   "PRIZE_SECTION",
                                   "demand_section :",
                                   "demand_section : 1 0",
                                   "demand_section 1 0 2 2 3 1",
                                   "# demands"}) {
        for (const auto& head : before) {
            std::string text = kTsplibHead;
            text.append(head).append(line).append("\n").append(data);
            text.append(head.empty() ? kTsplibCoords : "").append("EOF\n");
            INFO(text);
            REQUIRE_THROWS_AS(load_text(text), std::runtime_error);
        }
    }
    const std::string open = kTsplibHead + kTsplibCoords + node_weight;
    for (const std::string name :
         {"NODE_COORD", "DEMAND", "DEPOT", "EDGE_WEIGHT", "NODE_WEIGHT", "PROFIT"}) {
        std::string line = name;
        line.append(" section");
        std::string text = open;
        text.append(line).append("\n").append(data);
        rejects_text(text, "line \"" + line + "\" names a section, but is not its section line");
    }
    rejects_text(open + "PRIZE_SECTION\n" + data, R"(unknown section "PRIZE_SECTION")");
    for (const std::string line :
         {"1 0", "1, 0", "1 : 0", "1\xEF\xBC\x9A 0", "-1 0", "(1) 0", "5", "1e5", ".5 1"}) {
        rejects_text(open + line + "\n", "line \"" + line + "\" is data outside a section");
    }
    // With the name itself, each of those files loads.
    for (const auto& head : before) {
        std::string text = kTsplibHead;
        text.append(head).append("DEMAND_SECTION\n").append(data);
        text.append(head.empty() ? kTsplibCoords : "").append("EOF\n");
        INFO(text);
        REQUIRE(load_text(text).demand(0, 1) == 2.0);
    }
    // A line that is not all numbers ends a section that is skipped, whatever
    // its script, so the data after it is not skipped with it.
    for (const std::string line :
         {"NOTE : x", "\xE9\x9C\x80\xE6\xB1\x82", "2. DEMANDS", "-", "*****"}) {
        std::string text = kTsplibHead;
        text.append(kTsplibCoords).append("DISPLAY_DATA_SECTION\n1 0 0\n").append(line);
        text.append("\n1 0\n2 2\n3 1\n");
        rejects_text(text, R"(line "1 0" is data outside a section)");
    }
    rejects_text(kTsplibHead + kTsplibCoords + "DISPLAY_DATA_SECTION\n1, 0 0\n",
                 R"(line "1, 0 0" is data outside a section)");

    // Refused although they are prose: telling them from data lines would let
    // data in another spelling through.
    for (const std::string line : {"5-10 vehicles", "1,000 customers"}) {
        rejects_text(open + line + "\n", "line \"" + line + "\" is data outside a section");
    }

    // Prose, and a name after a colon, are still accepted.
    for (const std::string line :
         {"generated by x", "3 vehicles", "# prose", "----", "VEHICLES : 5",
          "COMMENT : see DEMAND_SECTION", "NOTE : DEMAND_SECTION follows", "NOTE : 1 0"}) {
        std::string text = kTsplibHead;
        text.append(line).append("\n").append(kTsplibCoords).append(kTsplibDemand);
        INFO(text);
        REQUIRE(load_text(text).demand(0, 1) == 2.0);
    }
    REQUIRE(load_text(kTsplibHead + kTsplibCoords + "EOF\n").demand(0, 1) == 0.0);
}

TEST_CASE("The TSPLIB loader skips the sections of TSPLIB 95 it does not use", "[io]") {
    for (const std::string section : {"DISPLAY_DATA", "EDGE_DATA", "FIXED_EDGES", "TOUR"}) {
        for (const std::string colon : {"", " :"}) {
            std::string text = kTsplibHead;
            text.append(kTsplibCoords).append(section).append("_SECTION").append(colon);
            text.append("\n1 0 0\n2 1.5 -1\nCAPACITY : 9\n3 0 1\n-1\n").append(kTsplibDemand);
            INFO(text);
            const auto prob = load_text(text + "EOF\n");
            REQUIRE(prob.capacity() == 9.0);
            REQUIRE(prob.demand(0, 1) == 2.0);
        }
    }
}

TEST_CASE("The TSPLIB loader rejects empty sections and surplus profits", "[io]") {
    const std::string open = kTsplibHead + kTsplibCoords;
    rejects_text(open + "DEMAND_SECTION\nEOF\n", "DEMAND_SECTION must have DIMENSION lines");
    rejects_text(open + "PROFIT_SECTION\nEOF\n", "PROFIT_SECTION has 0 values, DIMENSION is 3");
    rejects_text(open + "NODE_WEIGHT_SECTION\nEOF\n",
                 "NODE_WEIGHT_SECTION has 0 values, DIMENSION is 3");
    rejects_text(open + "PROFIT_SECTION\n1 0\n2 5\n3 4\n1 0\nEOF\n",
                 "PROFIT_SECTION has 4 values, DIMENSION is 3");
    rejects_text(open + "NODE_WEIGHT_SECTION\n0 -5 -4 -3\nEOF\n",
                 "NODE_WEIGHT_SECTION has 4 values, DIMENSION is 3");
    rejects_text("NAME : t\nCAPACITY : 7\n" + kTsplibCoords +
                     "NODE_WEIGHT_SECTION\n0 -5 -4 -3\nDIMENSION : 3\nEOF\n",
                 "NODE_WEIGHT_SECTION has 4 values, DIMENSION is 3");
    // An empty EDGE_WEIGHT_SECTION loaded the Euclidean costs, and a
    // DEPOT_SECTION without an id the first node.
    const std::string weights = "EDGE_WEIGHT_SECTION\n0 1 2\n1 0 3\n2 3 0\n";
    const std::string no_weights =
        "EDGE_WEIGHT_SECTION has 0 weights, FULL_MATRIX with DIMENSION 3 needs 9";
    rejects_text(open + "EDGE_WEIGHT_SECTION\nEOF\n", no_weights);
    rejects_text(open + "EDGE_WEIGHT_SECTION\nDISPLAY_DATA_SECTION\n0 1 2\n1 0 3\n2 3 0\nEOF\n",
                 no_weights);
    for (const std::string depot : {"", "-1\n", "DISPLAY_DATA_SECTION\n1\n-1\n"}) {
        std::string text = open;
        text.append("DEPOT_SECTION\n").append(depot);
        rejects_text(text, "DEPOT_SECTION has no depot id");
    }
    REQUIRE(load_text("NAME : t\nDIMENSION : 1\nCAPACITY : 7\nEDGE_WEIGHT_FORMAT : LOWER_ROW\n"
                      "EDGE_WEIGHT_SECTION\nEOF\n")
                .num_nodes() == 1);

    // With explicit weights the coordinates are not used, so three of them are
    // read and more than DIMENSION lines are an error: they were the demands.
    const std::string coords3 = "NODE_COORD_SECTION\n1 0 0 1\n2 1 0 1\n3 0 1 1\n";
    for (const bool weights_first : {true, false}) {
        std::string text = kTsplibHead;
        text.append(weights_first ? weights : coords3).append(weights_first ? coords3 : weights);
        INFO(text);
        REQUIRE(load_text(text + "EOF\n").edge_costs() == std::vector<double>{1.0, 2.0, 3.0});
    }
    rejects_text(kTsplibHead + coords3 + "EOF\n",
                 R"(NODE_COORD_SECTION line "1 0 0 1" has three coordinates, EUC_2D (no )"
                 R"(EDGE_WEIGHT_TYPE) takes two)");
    for (const std::string demand : {"1 0\n2 2\n3 1\n", "1 0 0\n2 2 3\n3 1 4\n"}) {
        std::string text = kTsplibHead;
        text.append(weights).append(kTsplibCoords).append(demand);
        INFO(text);
        REQUIRE_THROWS_AS(load_text(text + "EOF\n"), std::runtime_error);
    }
    rejects_text(kTsplibHead + weights + "NODE_COORD_SECTION\n1 0 0\n2 1 0\nEOF\n",
                 "NODE_COORD_SECTION has 2 nodes, DIMENSION is 3");
    // Their values were concatenated, also when the two made up n together.
    rejects_text(open + "PROFIT_SECTION\n1 0\n2 5\nNODE_WEIGHT_SECTION\n-4\nEOF\n",
                 "both PROFIT_SECTION and NODE_WEIGHT_SECTION");
}

TEST_CASE("The TSPLIB loader ignores a byte order mark", "[io]") {
    const std::string bom = "\xEF\xBB\xBF";
    const std::string rest = kTsplibCoords + kTsplibDemand + "EOF\n";
    for (const std::string head :
         {"NAME : t\nDIMENSION : 3\nCAPACITY : 7\n", "DIMENSION : 3\nCAPACITY : 7\n",
          "CAPACITY : 7\nDIMENSION : 3\n"}) {
        INFO(head);
        std::string text = bom;
        text.append(head).append(rest);
        const auto prob = load_text(text);
        REQUIRE(prob.capacity() == 7.0);
        REQUIRE(prob.demand(0, 1) == 2.0);
        // Detected by content as well, from the keywords that detection knows.
        if (!head.starts_with("CAPACITY")) {
            REQUIRE(load_text(text, ".txt").demand(0, 1) == 2.0);
        }
    }
    REQUIRE(load_text(bom + kTsplibCoords + kTsplibDemand + kTsplibHead).demand(0, 1) == 2.0);
}

TEST_CASE("The numeric loader rejects a source with no target", "[io]") {
    // #127: a lone trailing "2" loaded as an s-t path from node 2 to node 0.
    const std::string body =
        "3 6\n"
        "0 0 0\n1 5 2\n2 4 1\n"
        "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n2 1 1\n"
        "4\n";
    const auto lone = write_temp("cptp_numeric_lone_source.txt", body + "2\n");
    REQUIRE_THROWS_MATCHES(
        cptp::io::load_numeric(lone), std::runtime_error,
        Catch::Matchers::Message("numeric: expected \"source target\", found a source only"));
    std::filesystem::remove(lone);

    const auto pair = write_temp("cptp_numeric_source_target.txt", body + "2 1\n");
    const auto path = cptp::io::load_numeric(pair);
    std::filesystem::remove(pair);
    REQUIRE(path.source() == 2);
    REQUIRE(path.target() == 1);

    const auto none = write_temp("cptp_numeric_no_source.txt", body);
    const auto tour = cptp::io::load_numeric(none);
    std::filesystem::remove(none);
    REQUIRE(tour.source() == 0);
    REQUIRE(tour.target() == 0);
}

TEST_CASE("The numeric loader rejects a capacity or source/target that does not parse", "[io]") {
    // #130: a failed read fell back to "no limit" or a tour from node 0.
    const std::string arcs =
        "3 6\n"
        "0 0 0\n1 5 2\n2 4 1\n"
        "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n2 1 1\n";
    const auto rejects = [](const std::string& name, const std::string& text,
                            const std::string& message) {
        INFO(name);
        const auto path = write_temp(name, text);
        REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(path), std::runtime_error,
                               Catch::Matchers::Message(message));
        std::filesystem::remove(path);
    };
    const auto source = [](const std::string& t) {
        return "numeric: the source \"" + t + "\" is not an int";
    };
    const auto target = [](const std::string& t) {
        return "numeric: the target \"" + t + "\" is not an int";
    };
    const auto capacity = [](const std::string& t) {
        return "numeric: the capacity \"" + t + "\" is not a number";
    };
    rejects("cptp_numeric_text_source.txt", arcs + "4\nabc 1\n", source("abc"));
    rejects("cptp_numeric_overflow_source.txt", arcs + "4\n99999999999 1\n", source("99999999999"));
    // A failed >> consumes an overflowing or sign-only token: at end of file
    // these read as "no source line".
    rejects("cptp_numeric_overflow_source_end.txt", arcs + "4\n99999999999\n",
            source("99999999999"));
    rejects("cptp_numeric_sign_source_end.txt", arcs + "4\n-\n", source("-"));
    rejects("cptp_numeric_plus_minus_source.txt", arcs + "4\n+-1 1\n", source("+-1"));
    rejects("cptp_numeric_text_target.txt", arcs + "4\n2 x\n", target("x"));
    rejects("cptp_numeric_overflow_target_end.txt", arcs + "4\n2 99999999999\n",
            target("99999999999"));
    // With m = 1 a capacity token that is not a number hid the "s t" line.
    rejects("cptp_numeric_text_capacity.txt", arcs + "abc\n0 2\n", capacity("abc"));
    rejects("cptp_numeric_text_capacity_end.txt", arcs + "abc\n", capacity("abc"));
    rejects("cptp_numeric_overflow_capacity_end.txt", arcs + "1e999\n", capacity("1e999"));
    rejects("cptp_numeric_exponent_capacity_end.txt", arcs + "1e\n", capacity("1e"));
    rejects("cptp_numeric_sign_capacity_end.txt", arcs + "-\n", capacity("-"));

    // "+2" still reads as 2, as it did with operator>>.
    const auto plus = write_temp("cptp_numeric_plus_source.txt", arcs + "4\n+2 +1\n");
    const auto path = cptp::io::load_numeric(plus);
    std::filesystem::remove(plus);
    REQUIRE(path.source() == 2);
    REQUIRE(path.target() == 1);

    const auto frac = write_temp("cptp_numeric_fractional_capacity.txt", arcs + "2.5\n");
    const auto half = cptp::io::load_numeric(frac);
    std::filesystem::remove(frac);
    REQUIRE(half.capacities() == std::vector<double>{2.5});

    // No capacity line at all is still "no limit", and a tour.
    const auto none = write_temp("cptp_numeric_no_capacity.txt", arcs);
    const auto prob = cptp::io::load_numeric(none);
    std::filesystem::remove(none);
    REQUIRE(prob.capacities() == std::vector<double>{1e18});
    REQUIRE(prob.source() == 0);
    REQUIRE(prob.target() == 0);
}

TEST_CASE("The numeric loader rejects a short arc list", "[io]") {
    // #128: num_arcs = 6 with 5 arc lines read an uninitialized head.
    const auto expected =
        Catch::Matchers::Message("numeric: expected 6 arc lines of \"tail head cost\"");
    const auto short_arcs = write_temp("cptp_numeric_short_arcs.txt",
                                       "3 6\n"
                                       "0 0 0\n1 5 2\n2 4 1\n"
                                       "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n");
    REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(short_arcs), std::runtime_error, expected);
    std::filesystem::remove(short_arcs);

    // A truncated last arc line, cut off before its cost.
    const auto cut = write_temp("cptp_numeric_cut_arc.txt",
                                "3 6\n"
                                "0 0 0\n1 5 2\n2 4 1\n"
                                "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n2 1\n");
    REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(cut), std::runtime_error, expected);
    std::filesystem::remove(cut);

    // A short list followed by the capacity and "s t" lines: "10 0 2" was
    // read as the sixth arc and the file loaded as an unlimited tour.
    const auto trailing = write_temp("cptp_numeric_short_arcs_trailing.txt",
                                     "3 6\n"
                                     "0 0 0\n1 5 2\n2 4 1\n"
                                     "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n"
                                     "10\n0 2\n");
    REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(trailing), std::runtime_error, expected);
    std::filesystem::remove(trailing);

    // An arc line with a fourth field.
    const auto extra = write_temp("cptp_numeric_extra_arc_field.txt",
                                  "3 6\n"
                                  "0 0 0\n1 5 2\n2 4 1\n"
                                  "0 1 1\n1 0 1 7\n0 2 1\n2 0 1\n1 2 1\n2 1 1\n"
                                  "10\n");
    REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(extra), std::runtime_error, expected);
    std::filesystem::remove(extra);

    // Each field is parsed whole: "1.5" was read as the head 1 and the cost .5.
    const auto glued = write_temp("cptp_numeric_glued_arc.txt",
                                  "3 6\n"
                                  "0 0 0\n1 5 2\n2 4 1\n"
                                  "0 1.5\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n2 1 1\n"
                                  "10\n");
    REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(glued), std::runtime_error, expected);
    std::filesystem::remove(glued);

    // Blank lines between arcs are still accepted.
    const auto blank = write_temp("cptp_numeric_blank_arc_lines.txt",
                                  "3 6\n"
                                  "0 0 0\n1 5 2\n2 4 1\n\n"
                                  "0 1 1\n1 0 1\n\n0 2 1\n2 0 1\n1 2 1\n2 1 1\n"
                                  "10\n0 2\n");
    const auto prob = cptp::io::load_numeric(blank);
    std::filesystem::remove(blank);
    REQUIRE(prob.num_edges() == 3);
    REQUIRE(prob.capacities() == std::vector<double>{10.0});
    REQUIRE(prob.target() == 2);
}

TEST_CASE("The numeric loader rejects lines beyond the declared arcs", "[io]") {
    // #131: a sixth arc line with num_arcs = 5 loaded as capacity 2 and s-t
    // 1 -> 1, and the real "10" and "0 2" lines were ignored.
    const auto rejects = [](const std::string& name, const std::string& text,
                            const std::string& message) {
        INFO(name);
        const auto path = write_temp(name, text);
        REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(path), std::runtime_error,
                               Catch::Matchers::Message(message));
        std::filesystem::remove(path);
    };
    const std::string nodes = "0 0 0\n1 5 2\n2 4 1\n";
    const std::string five = "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n";
    rejects("cptp_numeric_extra_arc.txt", "3 5\n" + nodes + five + "2 1 1\n10\n0 2\n",
            "numeric: expected 1 capacities on one line, found 3");

    // m = 3: the extra arc reads as three capacities, and the real capacity
    // line as "s t".
    const std::string nodes3 = "0 0 0 0 0\n1 5 2 2 2\n2 4 1 1 1\n";
    rejects("cptp_numeric_extra_arc_m3.txt", "3 5 3\n" + nodes3 + five + "2 1 1\n10 10 10\n0 2\n",
            "numeric: expected \"source target\", found 3 fields");

    // Trailing fields on the "s t" line, and a line after it.
    const std::string body = "3 6\n" + nodes + five + "2 1 1\n10\n";
    rejects("cptp_numeric_st_extra_field.txt", body + "0 2 7\n",
            "numeric: expected \"source target\", found 3 fields");
    rejects("cptp_numeric_after_st.txt", body + "0 2\n\n5\n",
            R"(numeric: unexpected line after "source target": "5")");

    // Capacity and "s t" on one line, and m = 2 capacities split over lines.
    rejects("cptp_numeric_cap_st_one_line.txt", body.substr(0, body.size() - 3) + "10 0 2\n",
            "numeric: expected 1 capacities on one line, found 3");
    const std::string nodes2 = "0 0 0 0\n1 5 2 3\n2 4 1 6\n";
    rejects("cptp_numeric_split_caps.txt", "3 5 2\n" + nodes2 + five + "4\n7\n",
            "numeric: expected 2 capacities on one line, found 1");

    // Trailing blank lines are still accepted.
    const auto ok = write_temp("cptp_numeric_trailing_blank.txt", body + "0 2\n\n \t\n");
    const auto prob = cptp::io::load_numeric(ok);
    std::filesystem::remove(ok);
    REQUIRE(prob.capacities() == std::vector<double>{10.0});
    REQUIRE(prob.source() == 0);
    REQUIRE(prob.target() == 2);
}

TEST_CASE("The numeric loader rejects a bad m and node lines of the wrong width", "[io]") {
    // #132: "3 6 x" loaded with m = 1, "3 6 2.5" with m = 2, and an extra
    // node column shifted every later field.
    const auto rejects = [](const std::string& name, const std::string& text,
                            const std::string& message) {
        INFO(name);
        const auto path = write_temp(name, text);
        REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(path), std::runtime_error,
                               Catch::Matchers::Message(message));
        std::filesystem::remove(path);
    };
    const std::string nodes = "0 0 0\n1 5 2\n2 4 1\n";
    const std::string arcs = "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n2 1 1\n";
    const auto m = [](const std::string& t) {
        return "numeric: the number of capacity rows \"" + t + "\" is not a positive int";
    };
    rejects("cptp_numeric_text_m.txt", "3 6 x\n" + nodes + arcs, m("x"));
    rejects("cptp_numeric_overflow_m.txt", "3 6 99999999999\n" + nodes + arcs, m("99999999999"));
    rejects("cptp_numeric_fractional_m.txt", "3 6 2.5\n" + nodes + arcs, m("2.5"));
    rejects("cptp_numeric_zero_m.txt", "3 6 0\n" + nodes + arcs, m("0"));
    rejects("cptp_numeric_negative_m.txt", "3 6 -1\n" + nodes + arcs, m("-1"));
    const std::string first = R"(numeric: first line must be "num_nodes num_arcs [m]")";
    rejects("cptp_numeric_first_extra.txt", "3 6 1 7\n" + nodes + arcs, first);
    rejects("cptp_numeric_first_short.txt", "3\n" + nodes + arcs, first);
    rejects("cptp_numeric_first_text.txt", "3x 6\n" + nodes + arcs, first);

    const std::string width = R"(numeric: expected 3 node lines of "id profit" and 1 demands)";
    rejects("cptp_numeric_node_extra.txt", "3 6\n0 0 0\n1 5 2 9\n2 4 1\n" + arcs, width);
    rejects("cptp_numeric_node_short.txt", "3 6\n0 0 0\n1 5\n2 4 1\n" + arcs, width);
    rejects("cptp_numeric_node_count.txt", "3 0\n0 0 0\n1 5 2\n", width);
    rejects("cptp_numeric_node_id.txt", "3 6\n0 0 0\nx 5 2\n2 4 1\n" + arcs,
            R"(numeric: the node id "x" is not an int)");
    rejects("cptp_numeric_node_demand.txt", "3 6\n0 0 0\n1 5 2x\n2 4 1\n" + arcs,
            R"(numeric: the node field "2x" is not a number)");

    // m = 2: two demands per node; blank lines between nodes still load.
    const auto ok = write_temp("cptp_numeric_m2_nodes.txt",
                               "3 6 2\n\n0 0 0 0\n1 5 2 3\n\n2 4 1 6\n" + arcs + "4 7\n");
    const auto two = cptp::io::load_numeric(ok);
    std::filesystem::remove(ok);
    REQUIRE(two.capacities() == std::vector<double>{4.0, 7.0});
    REQUIRE(two.demands(1) == std::vector<double>{0.0, 3.0, 6.0});
    REQUIRE(two.profits() == std::vector<double>{0.0, 5.0, 4.0});
}

TEST_CASE("The numeric loader rejects negative counts and sizes nothing by a count", "[io]") {
    // #133: "-1 6" threw length_error, "3 -1" loaded with no arcs, and a huge
    // m or num_nodes was allocated before the lines it counts were read.
    const auto rejects = [](const std::string& name, const std::string& text,
                            const std::string& message) {
        INFO(name);
        const auto path = write_temp(name, text);
        REQUIRE_THROWS_MATCHES(cptp::io::load_numeric(path), std::runtime_error,
                               Catch::Matchers::Message(message));
        std::filesystem::remove(path);
    };
    const std::string nodes = "0 0 0\n1 5 2\n2 4 1\n";
    const std::string arcs = "0 1 1\n1 0 1\n0 2 1\n2 0 1\n1 2 1\n2 1 1\n";
    const std::string negative = "numeric: num_nodes and num_arcs must not be negative";
    rejects("cptp_numeric_negative_nodes.txt", "-1 6\n" + nodes + arcs, negative);
    rejects("cptp_numeric_negative_arcs.txt", "3 -1\n" + nodes, negative);

    // The largest counts fail at the first line they count, not in an
    // allocation.
    rejects("cptp_numeric_huge_m.txt", "3 6 2147483647\n" + nodes + arcs,
            R"(numeric: expected 3 node lines of "id profit" and 2147483647 demands)");
    rejects("cptp_numeric_huge_m_no_nodes.txt", "0 0 2147483647\n",
            "numeric: expected 2147483647 capacities");
    rejects("cptp_numeric_huge_m_short_caps.txt", "0 0 2147483647\n4 7\n",
            "numeric: expected 2147483647 capacities on one line, found 2");
    rejects("cptp_numeric_huge_nodes.txt", "2147483647 6\n" + nodes + arcs,
            R"(numeric: expected 2147483647 node lines of "id profit" and 1 demands)");
    rejects("cptp_numeric_huge_arcs.txt", "3 2147483647\n" + nodes + arcs,
            R"(numeric: expected 2147483647 arc lines of "tail head cost")");
}

TEST_CASE("Problem::build rejects an edge endpoint out of range", "[io]") {
    // #125: edge (1, 5) with num_nodes 4 wrote past static_graph's degree array.
    const auto range = Catch::Matchers::Message("edge endpoints must be in [0, num_nodes)");
    const auto rows = std::vector<std::vector<double>>{kRows[0]};
    const auto caps = std::vector<double>{kCaps[0]};
    for (const auto& [u, v] :
         {std::pair{1, 5}, std::pair{5, 1}, std::pair{1, 4}, std::pair{-1, 2}, std::pair{2, -1}}) {
        INFO("edge (" << u << ", " << v << ")");
        auto edges = kEdges;
        edges.back() = {u, v};
        cptp::Problem bad;
        REQUIRE_THROWS_MATCHES(bad.build(4, edges, kCosts, kProfits, rows, caps, 0, 0),
                               std::invalid_argument, range);
    }
}

TEST_CASE("Multicap: zero-demand cycles that are not negative keep their row",
          "[multicap][labeling]") {
    using cptp::preprocess::LabelRows;
    // Row 1 gives customers 1..3 zero demand (the depot has 1), edges cost 3
    // and profits are 3: every zero-demand 2-cycle costs 6 - 6 = 0, so the
    // labeling terminates on dominance and row 1 is kept (f = 0 at 1..3,
    // where row 0 alone reaches 3 - 3 = 0 too).
    cptp::Problem prob;
    prob.build(4, kEdges, std::vector<double>(6, 3.0), std::vector<double>{0.0, 3.0, 3.0, 3.0},
               std::vector<std::vector<double>>{{0.0, 1.0, 1.0, 1.0}, {1.0, 0.0, 0.0, 0.0}},
               std::vector<double>{3.0, 1.0}, 0, 0);
    REQUIRE_FALSE(cptp::preprocess::has_zero_demand_negative_cycle(prob, 1, prob.edge_costs(),
                                                                   prob.profits()));
    const auto row1 = cptp::preprocess::labeling_row(prob, 0, 1, prob.edge_costs(), prob.profits());
    REQUIRE_FALSE(row1.empty());
    REQUIRE_THAT(row1[1], WithinAbs(0.0, 1e-9));
    REQUIRE_FALSE(cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kAll).empty());
}

TEST_CASE("Multicap: the surrogate row fixes an edge no single row does", "[multicap][labeling]") {
    using cptp::preprocess::LabelRows;
    // Depot 0, customers 1, 2 (profit 1) and 3 (profit 15); edge (0,3) costs
    // 20, the others 1. Q = 10 on both rows, d0 = (0,4,7,5), d1 = (0,7,4,5):
    // 0-1-3 fits row 0 only (9 / 12), 0-2-3 row 1 only (12 / 9), so each row
    // alone reaches 3 at 2 - 16 = -14. The surrogate row d0/10 + d1/10 =
    // (0, 1.1, 1.1, 1.0) against 2 cuts both (2.1), leaving 0-3: 20 - 15 = 5.
    // No tour with 3 fits both rows, so the best is the empty tour (0) and
    // edge (1,3), lb = f[1] + 1 + f[3] = 0 + 1 + 5 = 6 > 0, is fixed.
    cptp::Problem prob;
    prob.build(4, kEdges, std::vector<double>{1.0, 1.0, 20.0, 1.0, 1.0, 1.0},
               std::vector<double>{0.0, 1.0, 1.0, 15.0},
               std::vector<std::vector<double>>{{0.0, 4.0, 7.0, 5.0}, {0.0, 7.0, 4.0, 5.0}},
               std::vector<double>{10.0, 10.0}, 0, 0);
    const auto all = cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kAll);
    const auto sur = cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kSurrogate);
    const auto first = cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kFirst);
    REQUIRE_THAT(all[3], WithinAbs(-14.0, 1e-9));
    REQUIRE_THAT(sur[3], WithinAbs(5.0, 1e-9));
    for (int32_t v = 0; v < prob.num_nodes(); ++v) {
        REQUIRE(sur[v] >= first[v]);
    }
    constexpr int32_t kEdge13 = 4;
    const double depot_profit = prob.profit(0);
    REQUIRE_FALSE(cptp::preprocess::edge_elimination(prob, all, all, 0.0, depot_profit)[kEdge13]);
    REQUIRE(cptp::preprocess::edge_elimination(prob, sur, sur, 0.0, depot_profit)[kEdge13]);

    // Vector labels cut both routes too (each breaks one row): f[3] = 5.
    cptp::preprocess::LabelingStats stats;
    const auto vec = cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kVector, -1, &stats);
    REQUIRE_THAT(vec[3], WithinAbs(5.0, 1e-9));
    REQUIRE(stats.labels > 0);
    REQUIRE(cptp::preprocess::edge_elimination(prob, vec, vec, 0.0, depot_profit)[kEdge13]);
}

TEST_CASE("Multicap: vector labels are never weaker than per-row or surrogate",
          "[multicap][labeling]") {
    using cptp::preprocess::LabelRows;
    for (int32_t m = 1; m <= 3; ++m) {
        INFO("m = " << m);
        const auto prob = make_problem(m);
        for (int32_t root = 0; root < prob.num_nodes(); ++root) {
            const auto vec = cptp::preprocess::labeling_from(prob, root, 0, LabelRows::kVector);
            const auto first = cptp::preprocess::labeling_from(prob, root, 0, LabelRows::kFirst);
            if (m == 1) {
                REQUIRE(vec == first);
                continue;
            }
            const auto all = cptp::preprocess::labeling_from(prob, root, 0, LabelRows::kAll);
            const auto sur = cptp::preprocess::labeling_from(prob, root, 0, LabelRows::kSurrogate);
            for (int32_t v = 0; v < prob.num_nodes(); ++v) {
                REQUIRE(vec[v] >= all[v]);
                REQUIRE(vec[v] >= sur[v]);
            }
        }
    }
}

TEST_CASE("Multicap: the vector labeling gives no bound past its deadline (#115)",
          "[multicap][labeling]") {
    using cptp::preprocess::LabelRows;
    const auto prob = make_problem(3);
    const auto past = std::chrono::steady_clock::now();
    cptp::preprocess::LabelingStats stats;
    REQUIRE(cptp::preprocess::labeling_vector(prob, 0, prob.edge_costs(), prob.profits(), 0, &stats,
                                              past)
                .empty());
    REQUIRE(stats.timed_out);
    // (Row 0 stops at the same deadline, so labeling_from then gives no bound:
    // see the #143 test below.) A deadline that does not pass changes nothing.
    stats = {};
    const auto later = std::chrono::steady_clock::now() + std::chrono::hours(1);
    REQUIRE(cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kVector, -1, &stats, later) ==
            cptp::preprocess::labeling_from(prob, 0, 0, LabelRows::kVector));
    REQUIRE_FALSE(stats.timed_out);
}

TEST_CASE("Multicap: row 0's labeling gives no bound past its deadline (#143)",
          "[multicap][labeling]") {
    using cptp::preprocess::LabelRows;
    const auto prob = make_problem(3);
    const auto past = std::chrono::steady_clock::now();
    bool timed_out = false;
    REQUIRE(cptp::preprocess::labeling_row(prob, 0, 0, prob.edge_costs(), prob.profits(), 0, past,
                                           &timed_out)
                .empty());
    REQUIRE(timed_out);
    // labeling_from then gives no bound either, under every row choice.
    for (const auto rows :
         {LabelRows::kFirst, LabelRows::kAll, LabelRows::kSurrogate, LabelRows::kVector}) {
        cptp::preprocess::LabelingStats stats;
        REQUIRE(cptp::preprocess::labeling_from(prob, 0, 0, rows, -1, &stats, past).empty());
        REQUIRE(stats.timed_out);
    }
    // A deadline that does not pass changes nothing.
    const auto later = std::chrono::steady_clock::now() + std::chrono::hours(1);
    for (const auto rows : {LabelRows::kFirst, LabelRows::kAll, LabelRows::kSurrogate}) {
        cptp::preprocess::LabelingStats stats;
        const auto bound = cptp::preprocess::labeling_from(prob, 0, 0, rows, -1, &stats, later);
        REQUIRE_FALSE(bound.empty());
        REQUIRE(bound == cptp::preprocess::labeling_from(prob, 0, 0, rows));
        REQUIRE_FALSE(stats.timed_out);
    }
}

TEST_CASE("Multicap: labeling_rows = vector keeps to time_limit (#115)",
          "[multicap][labeling][model]") {
    // The root vector labeling alone ran 972 s here under time_limit=120.
    constexpr double kLimit = 5.0;
    constexpr double kMargin = 5.0;
    auto prob = cptp::io::load("benchmarks/instances/multicap/spprclib/m10/B-n57-k7-20-m10.sppcc");
    cptp::Model model;
    model.set_problem(std::move(prob));
    const cptp::SolverOptions opts = {{"time_limit", std::to_string(kLimit)},
                                      {"output_flag", "false"},
                                      {"threads", "1"},
                                      {"labeling_rows", "vector"}};
    const auto start = std::chrono::steady_clock::now();
    (void)model.solve(opts);
    const double elapsed =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    REQUIRE(elapsed < kLimit + kMargin);
}

TEST_CASE("Multicap: the labelings before HiGHS leave it half the time_limit (#258)",
          "[multicap][labeling][model]") {
    using cptp::preprocess::kNoLabelingDeadline;
    using cptp::preprocess::labeling_deadline_after;
    const auto now = std::chrono::steady_clock::now();
    REQUIRE(labeling_deadline_after(now, 0.0) == kNoLabelingDeadline);
    REQUIRE(labeling_deadline_after(now, -1.0) == kNoLabelingDeadline);
    REQUIRE(labeling_deadline_after(now, 1e9) == kNoLabelingDeadline);
    REQUIRE(labeling_deadline_after(now, std::numeric_limits<double>::infinity()) ==
            kNoLabelingDeadline);
    REQUIRE(labeling_deadline_after(now, 1.5) - now == std::chrono::milliseconds(1500));
    REQUIRE(cptp::preprocess::kPreprocessLabelingShare == 0.5);
    REQUIRE(labeling_deadline_after(now, 3.0, 0.5) - now == std::chrono::milliseconds(1500));
    // The limit, not its share, decides whether there is one.
    REQUIRE(labeling_deadline_after(now, 1.5e9, 0.5) == kNoLabelingDeadline);
    REQUIRE(labeling_deadline_after(now, -1.0, 0.5) == kNoLabelingDeadline);

    // The root vector labeling runs far past the limit here (#115), so it is
    // cut off at half the limit, and HiGHS starts with most of the rest left
    // (the local search is quick here).
    constexpr double kLimit = 6.0;
    auto prob = cptp::io::load("benchmarks/instances/multicap/spprclib/m10/B-n57-k7-20-m10.sppcc");
    cptp::Model model;
    model.set_problem(std::move(prob));
    std::ostringstream log;
    {
        struct CoutRedirect {
            std::streambuf* old;
            ~CoutRedirect() { std::cout.rdbuf(old); }
        } redirect{std::cout.rdbuf(log.rdbuf())};
        (void)model.solve({{"time_limit", std::to_string(kLimit)},
                           {"output_flag", "true"},
                           {"threads", "1"},
                           {"labeling_rows", "vector"}});
    }
    const std::string text = log.str();
    INFO(text);
    REQUIRE(text.contains("labeling stopped at half the time_limit"));
    const std::regex offset(R"(HiGHS start offset \(preprocessing\): ([0-9.]+)s)");
    std::smatch m;
    REQUIRE(std::regex_search(text, m, offset));
    const double highs_start = std::stod(m[1].str());
    REQUIRE(highs_start >= cptp::preprocess::kPreprocessLabelingShare * kLimit);
    REQUIRE(highs_start < 0.75 * kLimit);
}

namespace {

/// A survey-like instance (#246) on 200 nodes: zero travel cost, a capacity
/// that does not bind, and the distances on an edge resource row (the
/// battery) good for 5 of the longest legs.
cptp::Problem make_survey_like_n200() {
    constexpr double kLegs = 5.0;
    const auto loaded = cptp::io::load("benchmarks/instances/roberti/M-n200-k16_a.vrp");
    const auto& g = loaded.graph();
    std::vector<cptp::Edge> edges;
    for (auto e : g.edges()) {
        edges.push_back({std::min(g.edge_source(e), g.edge_target(e)),
                         std::max(g.edge_source(e), g.edge_target(e))});
    }
    double longest_leg = 0.0;
    for (double c : loaded.edge_costs()) {
        longest_leg = std::max(longest_leg, c);
    }
    std::vector<double> demands = loaded.demands();
    const double total_demand = std::accumulate(demands.begin(), demands.end(), 0.0);
    cptp::Problem prob;
    prob.build(loaded.num_nodes(), edges,
               std::vector<double>(static_cast<size_t>(loaded.num_edges()), 0.0), loaded.profits(),
               {std::move(demands)}, {total_demand}, loaded.source(), loaded.target(),
               {cptp::EdgeResourceRow{.edge_amounts = loaded.edge_costs(),
                                      .node_amounts = {},
                                      .limit = kLegs * longest_leg}});
    return prob;
}

}  // namespace

TEST_CASE("Multicap: the warm-start local search leaves HiGHS half the time left (#259)",
          "[multicap][heuristic][model]") {
    using cptp::preprocess::kNoLabelingDeadline;
    using cptp::preprocess::share_of_time_left;
    using std::chrono::milliseconds;
    const auto now = std::chrono::steady_clock::now();
    REQUIRE(cptp::preprocess::kWarmStartLsShare == 0.5);
    REQUIRE(share_of_time_left(now, now + milliseconds(3000), 0.5) - now == milliseconds(1500));
    REQUIRE(share_of_time_left(now, kNoLabelingDeadline, 0.5) == kNoLabelingDeadline);
    // A deadline that has passed stays as it is: the local search does no start.
    REQUIRE(share_of_time_left(now, now - milliseconds(10), 0.5) == now - milliseconds(10));
    REQUIRE(share_of_time_left(now, now, 0.5) == now);

    // On make_survey_like_n200 the local search's 100000 starts take far
    // longer than the limit; the labeling's tiny pop budget ends it at once.
    // The local search then stops at half the limit, before its last start,
    // and HiGHS starts with most of the other half; it started at the limit,
    // with 0.1 s, when the local search had all of it.
    constexpr double kLimit = 4.0;
    cptp::Model model;
    model.set_problem(make_survey_like_n200());
    std::ostringstream log;
    {
        struct CoutRedirect {
            std::streambuf* old;
            ~CoutRedirect() { std::cout.rdbuf(old); }
        } redirect{std::cout.rdbuf(log.rdbuf())};
        (void)model.solve({{"time_limit", std::to_string(kLimit)},
                           {"output_flag", "true"},
                           {"threads", "1"},
                           {"preproc_fast_restarts", "100000"},
                           {"labeling_max_queue_pops", "1000"}});
    }
    const std::string text = log.str();
    INFO(text);
    std::smatch m;
    REQUIRE(std::regex_search(text, m, std::regex(R"(Local search:\n  starts=([0-9]+) )")));
    const int requested_starts = std::stoi(m[1].str());
    // The final progress line: starts done when the local search returned.
    REQUIRE(std::regex_search(text, m,
                              std::regex(R"(\n +([0-9]+) +[0-9]+ +\S+ +[0-9]+ +[0-9.]+s\n)"
                                         R"(Preprocess restart:)")));
    REQUIRE(std::stoi(m[1].str()) < requested_starts);
    REQUIRE(std::regex_search(text, m,
                              std::regex(R"(HiGHS start offset \(preprocessing\): ([0-9.]+)s)")));
    const double highs_start = std::stod(m[1].str());
    // Not cut close under a loaded ctest -j: the local search runs past its
    // deadline by up to one row of a local_search() scan (#262), and the
    // formulation is built after it; HiGHS started at kLimit or later before.
    REQUIRE(highs_start >= 0.4 * kLimit);
    REQUIRE(highs_start < 0.9 * kLimit);
}

TEST_CASE("Multicap: an LP-guided heuristic call stops at the solve's deadline (#260)",
          "[multicap][heuristic]") {
    using std::chrono::steady_clock;
    const auto prob = make_survey_like_n200();
    const auto m = static_cast<size_t>(prob.num_edges());
    const auto n = static_cast<size_t>(prob.num_nodes());
    // Every edge and node above the LP-threshold and RINS thresholds: their
    // reduced graphs are the whole graph, and the 3200 restarts take far
    // longer than the bound below with no deadline.
    const std::vector<double> x_lp(m, 0.3);
    const std::vector<double> y_lp(n, 0.6);
    const std::vector<double> incumbent;
    auto run = [&](steady_clock::time_point deadline) {
        return cptp::heuristic::lp_guided_heuristic(prob, x_lp, y_lp, incumbent, 0.0, 0, 3200, 7,
                                                    0.1, 0.5, 0.1, 0.3, 1, deadline);
    };

    // A deadline that has passed starts no restart, with no budget set.
    const auto passed = run(steady_clock::now());
    CHECK(passed.col_values.empty());
    CHECK_FALSE(std::isfinite(passed.objective));

    // One a little ahead ends the call within one ILS round of it.
    constexpr auto kAhead = std::chrono::milliseconds(300);
    const auto start = steady_clock::now();
    (void)run(start + kAhead);
    const double elapsed = std::chrono::duration<double>(steady_clock::now() - start).count();
    REQUIRE(elapsed < 2.0);
}

TEST_CASE("Multicap: the in-tree LP-guided heuristic keeps to time_limit (#260)",
          "[multicap][heuristic][model]") {
    // HiGHS checks its limit only between its own steps, so the solve ended
    // as far past it as a heuristic call ran: 38 s on a survey n200 instance.
    // Here 1000000 restarts make one call far longer than the limit when it
    // has no deadline, run at the first node: two threads, since one worker
    // queries user solutions only every 10000 nodes. One root cut round
    // starts it at about 0.3 s, not 2.7 s, so a loaded ctest -j still
    // reaches it within the limit.
    constexpr double kLimit = 4.0;
    cptp::Model model;
    model.set_problem(cptp::io::load("benchmarks/instances/roberti/E-n76-k10_a.vrp"));
    std::ostringstream log;
    {
        struct CoutRedirect {
            std::streambuf* old;
            ~CoutRedirect() { std::cout.rdbuf(old); }
        } redirect{std::cout.rdbuf(log.rdbuf())};
        (void)model.solve({{"time_limit", std::to_string(kLimit)},
                           {"output_flag", "true"},
                           {"threads", "2"},
                           {"root_sepa_rounds", "1"},
                           {"heu_lpg_node_interval", "1"},
                           {"heu_lpg_deterministic_restarts", "1000000"}});
    }
    const std::string text = log.str();
    INFO(text);
    std::smatch m;
    REQUIRE(std::regex_search(text, m, std::regex(R"(Heuristic:  calls=([0-9]+) )")));
    REQUIRE(std::stoi(m[1].str()) >= 1);
    REQUIRE(std::regex_search(
        text, m, std::regex(R"(Total elapsed \(preprocessing \+ HiGHS\): ([0-9.]+)s)")));
    REQUIRE(std::stod(m[1].str()) < kLimit + 2.0);
}

TEST_CASE("Multicap: the surrogate row needs two bounded rows", "[multicap][labeling]") {
    using cptp::preprocess::LabelRows;
    REQUIRE(cptp::preprocess::surrogate_row(make_problem(1)).demand.empty());
    const auto prob = make_problem(1);
    for (int32_t root = 0; root < prob.num_nodes(); ++root) {
        REQUIRE(cptp::preprocess::labeling_from(prob, root, 0, LabelRows::kSurrogate) ==
                cptp::preprocess::labeling_from(prob, root, 0, LabelRows::kFirst));
    }
    // Rows 0 and 1 qualify (Q = 3, 3): s = d0/3 + d1/3 against 2 (+ slack).
    const auto row = cptp::preprocess::surrogate_row(make_problem(2));
    REQUIRE_THAT(row.demand[1], WithinAbs(1.0, 1e-12));
    REQUIRE_THAT(row.capacity, WithinAbs(2.0, 1e-6));
}

TEST_CASE("Multicap: labeling_rows = all keeps every row's optimum", "[multicap][labeling]") {
    struct Case {
        int32_t rows;
        double objective;
    };
    for (const auto& c : {Case{1, -29.0}, Case{2, -20.0}, Case{3, -18.0}}) {
        INFO("m = " << c.rows);
        for (const char* rows : {"all", "surrogate", "vector"}) {
            INFO("labeling_rows = " << rows);
            cptp::Model model;
            fill_model(model, c.rows);
            model.set_depot(0);
            auto opts = kQuiet;
            opts.emplace_back("labeling_root", "walk");  // ng-paths would replace its bounds
            opts.emplace_back("labeling_rows", rows);
            const auto result = model.solve(opts);
            REQUIRE(result.is_optimal());
            REQUIRE_THAT(result.objective, WithinAbs(c.objective, 1e-6));
            require_tour_fits(model.problem(), result.tour);
        }
    }
    REQUIRE_THROWS_AS(cptp::preprocess::parse_label_rows("every"), std::invalid_argument);
}

namespace {

// The exact minimum net cost of a (possibly non-elementary) walk from root to
// each node under one row, by DP over (accumulated demand, node): with integer
// demands >= 1 every step adds demand, so level d only reads lower levels.
std::vector<double> brute_force_labeling(const cptp::Problem& prob, int32_t root) {
    constexpr double kInf = std::numeric_limits<double>::infinity();
    const auto n = static_cast<size_t>(prob.num_nodes());
    const auto q = static_cast<size_t>(prob.capacity());
    const auto& graph = prob.graph();
    std::vector<std::vector<double>> g(q + 1, std::vector<double>(n, kInf));
    g[static_cast<size_t>(prob.demand(root))][static_cast<size_t>(root)] = -prob.profit(root);
    std::vector<double> best(n, kInf);
    for (size_t d = 0; d <= q; ++d) {
        for (int32_t v = 0; v < prob.num_nodes(); ++v) {
            const auto dv = static_cast<size_t>(prob.demand(v));
            if (dv <= d) {
                for (auto e : graph.incident_edges(v)) {
                    const int32_t u = graph.other_endpoint(e, v);
                    g[d][static_cast<size_t>(v)] = std::min(
                        g[d][static_cast<size_t>(v)],
                        g[d - dv][static_cast<size_t>(u)] + prob.edge_cost(e) - prob.profit(v));
                }
            }
            best[static_cast<size_t>(v)] =
                std::min(best[static_cast<size_t>(v)], g[d][static_cast<size_t>(v)]);
        }
    }
    return best;
}

}  // namespace

TEST_CASE("Labeling: every live label is extended (#111)", "[labeling]") {
    // Random complete graphs with integer demands >= 1, against the exact DP.
    // Queueing (node, index) let erase_if shift a queued label's index onto a
    // newer one, so a live label went unextended and f came out too high.
    std::mt19937 rng(111);
    std::uniform_int_distribution<int> cost(1, 20);
    std::uniform_int_distribution<int> profit(0, 30);
    std::uniform_int_distribution<int> dem(1, 4);
    constexpr int32_t kNodes = 7;
    for (int trial = 0; trial < 300; ++trial) {
        std::vector<cptp::Edge> edges;
        std::vector<double> costs;
        for (int32_t u = 0; u < kNodes; ++u) {
            for (int32_t v = u + 1; v < kNodes; ++v) {
                edges.push_back({u, v});
                costs.push_back(cost(rng));
            }
        }
        std::vector<double> profits(kNodes);
        std::vector<double> demands(kNodes);
        for (int32_t v = 0; v < kNodes; ++v) {
            profits[static_cast<size_t>(v)] = profit(rng);
            demands[static_cast<size_t>(v)] = dem(rng);
        }
        cptp::Problem prob;
        prob.build(kNodes, edges, costs, profits, std::vector<std::vector<double>>{demands},
                   std::vector<double>{12.0}, 0, 0);
        const auto got =
            cptp::preprocess::labeling_row(prob, 0, 0, prob.edge_costs(), prob.profits());
        const auto want = brute_force_labeling(prob, 0);
        INFO("trial " << trial);
        REQUIRE(got.size() == want.size());
        for (size_t v = 0; v < want.size(); ++v) {
            INFO("node " << v);
            REQUIRE_THAT(got[v], WithinAbs(want[v], 1e-9));
        }
    }
}

namespace {

// The exact minimum net cost of a walk from root to each node at each load
// under one row, as brute_force_labeling, indexed g[d][v]. With two_cycle the
// walk never goes u -> v -> u: the DP then runs over (load, node, predecessor).
std::vector<std::vector<double>> brute_force_loads(const cptp::Problem& prob, int32_t root,
                                                   bool two_cycle) {
    constexpr double kInf = std::numeric_limits<double>::infinity();
    const int32_t n = prob.num_nodes();
    const auto q = static_cast<size_t>(prob.capacity());
    const auto& graph = prob.graph();
    const auto none = static_cast<size_t>(n);  // the root's predecessor
    // h[d][v][p], p == none for the root label
    std::vector h(q + 1, std::vector(static_cast<size_t>(n), std::vector<double>(none + 1, kInf)));
    h[static_cast<size_t>(prob.demand(root))][static_cast<size_t>(root)][none] = -prob.profit(root);
    for (size_t d = 0; d <= q; ++d) {
        for (int32_t u = 0; u < n; ++u) {
            for (size_t p = 0; p <= none; ++p) {
                const double cost = h[d][static_cast<size_t>(u)][p];
                if (cost >= kInf) {
                    continue;
                }
                for (auto e : graph.incident_edges(u)) {
                    const int32_t v = graph.other_endpoint(e, u);
                    if (two_cycle && static_cast<size_t>(v) == p) {
                        continue;
                    }
                    const size_t dv = d + static_cast<size_t>(prob.demand(v));
                    if (dv > q) {
                        continue;
                    }
                    auto& next = h[dv][static_cast<size_t>(v)][static_cast<size_t>(u)];
                    next = std::min(next, cost + prob.edge_cost(e) - prob.profit(v));
                }
            }
        }
    }
    std::vector g(q + 1, std::vector<double>(static_cast<size_t>(n), kInf));
    for (size_t d = 0; d <= q; ++d) {
        for (size_t v = 0; v < static_cast<size_t>(n); ++v) {
            g[d][v] = *std::ranges::min_element(h[d][v]);
        }
    }
    return g;
}

// The exact load-consistent join of two such tables over edge e = (u, v):
// min over d1 + d2 <= cap of gf[d1][u] + c_e + gb[d2][v] + correction, both
// orientations.
double brute_force_join(const cptp::Problem& prob, int32_t e,
                        const std::vector<std::vector<double>>& gf,
                        const std::vector<std::vector<double>>& gb, double cap, double correction) {
    const auto& graph = prob.graph();
    const auto u = static_cast<size_t>(graph.edge_source(e));
    const auto v = static_cast<size_t>(graph.edge_target(e));
    double best = std::numeric_limits<double>::infinity();
    for (size_t d1 = 0; d1 < gf.size(); ++d1) {
        for (size_t d2 = 0; d2 < gb.size(); ++d2) {
            if (static_cast<double>(d1 + d2) > cap) {
                continue;
            }
            best = std::min({best, gf[d1][u] + gb[d2][v], gf[d1][v] + gb[d2][u]});
        }
    }
    return best + prob.edge_cost(e) + correction;
}

}  // namespace

TEST_CASE("Labeling: load join and 2-cycle elimination match an exact DP (#144)", "[labeling]") {
    // Random complete graphs with integer demands >= 1, as the #111 test, for
    // a tour (s = t = 0) and a path (s = 0, t = 6), with and without 2-cycle
    // elimination: f is the DP's per-node minimum and every edge's bound is
    // the exact join of the two halves' loads.
    constexpr double kInf = std::numeric_limits<double>::infinity();
    std::mt19937 rng(144);
    std::uniform_int_distribution<int> cost(1, 20);
    std::uniform_int_distribution<int> profit(0, 30);
    std::uniform_int_distribution<int> dem(1, 4);
    constexpr int32_t kNodes = 7;
    constexpr double kQ = 12.0;
    for (int trial = 0; trial < 200; ++trial) {
        std::vector<cptp::Edge> edges;
        std::vector<double> costs;
        for (int32_t u = 0; u < kNodes; ++u) {
            for (int32_t v = u + 1; v < kNodes; ++v) {
                edges.push_back({u, v});
                costs.push_back(cost(rng));
            }
        }
        std::vector<double> profits(kNodes);
        std::vector<double> demands(kNodes);
        for (int32_t v = 0; v < kNodes; ++v) {
            profits[static_cast<size_t>(v)] = profit(rng);
            demands[static_cast<size_t>(v)] = dem(rng);
        }
        for (const int32_t target : {0, kNodes - 1}) {
            cptp::Problem prob;
            prob.build(kNodes, edges, costs, profits, std::vector<std::vector<double>>{demands},
                       std::vector<double>{kQ}, 0, target);
            const bool tour = prob.is_tour();
            const double correction = tour ? prob.profit(0) : 0.0;
            const double cap = kQ + (tour ? prob.demand(0) : 0.0);
            for (const bool two_cycle : {false, true}) {
                INFO("trial " << trial << " target " << target << " two_cycle " << two_cycle);
                cptp::preprocess::LabelFronts ff;
                cptp::preprocess::LabelFronts fb;
                const auto f = cptp::preprocess::labeling_row(
                    prob, 0, 0, prob.edge_costs(), prob.profits(), 0,
                    cptp::preprocess::kNoLabelingDeadline, nullptr, two_cycle, &ff);
                const auto b =
                    tour ? f
                         : cptp::preprocess::labeling_row(
                               prob, target, 0, prob.edge_costs(), prob.profits(), 0,
                               cptp::preprocess::kNoLabelingDeadline, nullptr, two_cycle, &fb);
                const auto gf = brute_force_loads(prob, 0, two_cycle);
                const auto gb = tour ? gf : brute_force_loads(prob, target, two_cycle);
                for (size_t v = 0; v < static_cast<size_t>(kNodes); ++v) {
                    INFO("node " << v);
                    double want = kInf;
                    for (const auto& level : gf) {
                        want = std::min(want, level[v]);
                    }
                    REQUIRE_THAT(f[v], WithinAbs(want, 1e-9));
                }
                const auto lb = cptp::preprocess::edge_lower_bounds(prob, f, b, correction, &ff,
                                                                    tour ? &ff : &fb);
                for (auto e : prob.graph().edges()) {
                    INFO("edge " << e);
                    const double want = brute_force_join(prob, e, gf, gb, cap, correction);
                    if (want >= kInf) {
                        REQUIRE(lb[static_cast<size_t>(e)] >= kInf);
                    } else {
                        REQUIRE_THAT(lb[static_cast<size_t>(e)], WithinAbs(want, 1e-9));
                    }
                }
            }
        }
    }
}

TEST_CASE("Multicap: labeling_join = load and labeling_2cycle keep the optimum (#144)",
          "[multicap][labeling]") {
    struct Case {
        int32_t rows;
        double objective;
    };
    for (const auto& c : {Case{1, -29.0}, Case{2, -20.0}, Case{3, -18.0}}) {
        INFO("m = " << c.rows);
        for (const char* join : {"min", "load"}) {
            for (const char* two_cycle : {"false", "true"}) {
                INFO("labeling_join = " << join << ", labeling_2cycle = " << two_cycle);
                cptp::Model model;
                fill_model(model, c.rows);
                model.set_depot(0);
                auto opts = kQuiet;
                opts.emplace_back("labeling_root", "walk");  // the labeling both options are for
                opts.emplace_back("labeling_join", join);
                opts.emplace_back("labeling_2cycle", two_cycle);
                const auto result = model.solve(opts);
                REQUIRE(result.is_optimal());
                REQUIRE_THAT(result.objective, WithinAbs(c.objective, 1e-6));
                require_tour_fits(model.problem(), result.tour);
            }
        }
    }
    cptp::Model model;
    fill_model(model, 1);
    model.set_depot(0);
    auto opts = kQuiet;
    opts.emplace_back("labeling_join", "max");
    REQUIRE_THROWS_AS(model.solve(opts), std::invalid_argument);
}

namespace {

// The next random s-t path instance (s = 0, t = 7, complete graph on 8 nodes)
// with a binding capacity of 10, drawn from `rng`.
cptp::Problem random_st_path_instance(std::mt19937& rng) {
    std::uniform_int_distribution<int> cost(1, 20);
    std::uniform_int_distribution<int> profit(0, 30);
    std::uniform_int_distribution<int> dem(1, 4);
    constexpr int32_t kNodes = 8;
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int32_t u = 0; u < kNodes; ++u) {
        for (int32_t v = u + 1; v < kNodes; ++v) {
            edges.push_back({u, v});
            costs.push_back(cost(rng));
        }
    }
    std::vector<double> profits(kNodes);
    std::vector<double> demands(kNodes);
    for (int32_t v = 0; v < kNodes; ++v) {
        profits[static_cast<size_t>(v)] = profit(rng);
        demands[static_cast<size_t>(v)] = dem(rng);
    }
    cptp::Problem prob;
    prob.build(kNodes, edges, costs, profits, std::vector<std::vector<double>>{demands},
               std::vector<double>{10.0}, 0, kNodes - 1);
    return prob;
}

}  // namespace

TEST_CASE("Labeling join: s-t path solves agree across labeling_join and 2cycle (#144)",
          "[multicap][labeling]") {
    // Random s-t path instances with a binding capacity: the load join and
    // 2-cycle elimination must not cut off the optimum that the plain join
    // (labeling_join = min) finds.
    std::mt19937 rng(1440);
    for (int trial = 0; trial < 20; ++trial) {
        const cptp::Problem prob = random_st_path_instance(rng);
        auto solve = [&](const char* join, const char* two_cycle) {
            cptp::Model model;
            model.set_problem(prob);
            auto opts = kQuiet;
            opts.emplace_back("labeling_root", "walk");  // the labeling both options are for
            opts.emplace_back("labeling_join", join);
            opts.emplace_back("labeling_2cycle", two_cycle);
            const auto result = model.solve(opts);
            REQUIRE(result.is_optimal());
            return result.objective;
        };
        INFO("trial " << trial);
        const double want = solve("min", "false");
        REQUIRE_THAT(solve("load", "false"), WithinAbs(want, 1e-6));
        REQUIRE_THAT(solve("min", "true"), WithinAbs(want, 1e-6));
        REQUIRE_THAT(solve("load", "true"), WithinAbs(want, 1e-6));
    }
}

TEST_CASE("Multistar: a zero GLM coefficient leaves the solve within its time limit (#188)",
          "[multicap][labeling][bounded]") {
    // Trial 16 of the #144 test above: the capacity less the terminals'
    // demand is Q = 6, so a GLM edge to a node of demand 3 has the
    // coefficient 1 - 2*3/6 = 0. Passed to HiGHS, that zero gave
    // an edge a NaN lower bound, and the labeling_join = load solve then never
    // returned, its time limit unchecked. ctest stops this test at 120 s
    // ([bounded] in CMakeLists.txt), well short of its default 1500 s.
    std::mt19937 rng(1440);
    for (int trial = 0; trial < 16; ++trial) {
        random_st_path_instance(rng);
    }
    const cptp::Problem prob = random_st_path_instance(rng);
    auto solve = [&](const char* join) {
        cptp::Model model;
        model.set_problem(prob);
        auto opts = kQuiet;
        opts.emplace_back("labeling_root", "walk");  // the labeling both options are for
        opts.emplace_back("labeling_join", join);
        opts.emplace_back("labeling_2cycle", "false");
        const auto result = model.solve(opts);
        REQUIRE(result.is_optimal());
        return result.objective;
    };
    const double want = solve("min");
    REQUIRE_THAT(solve("load"), WithinAbs(want, 1e-6));
}
