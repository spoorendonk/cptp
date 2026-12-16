// The TSPLIB format for edge resource rows (#243): EDGE_LIMIT,
// EDGE_RESOURCE_SECTION, NODE_AMOUNT_SECTION, TRAVEL_COST_SCALE, and OPLib's
// COST_LIMIT and NODE_SCORE_SECTION.

#include "core/io.h"
#include "core/problem.h"
#include "model/model.h"
#include "sep/separator.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

using Catch::Matchers::WithinAbs;

namespace {

// The file's name is this process's own: ctest runs the cases that share this
// helper in parallel processes, also from two worktrees.
cptp::Problem load_text(const std::string& text) {
    static const std::string kStem = "cptp_edge_rows_text_" +
                                     std::to_string(std::random_device{}()) + "_" +
                                     std::to_string(std::random_device{}());
    const auto path = std::filesystem::temp_directory_path() / (kStem + ".vrp");
    std::ofstream(path) << text;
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

// Four nodes on a 3 x 4 rectangle: EUC_2D distances d12 = 3, d13 = 4, d14 = 5,
// d23 = 5, d24 = 4, d34 = 3. Edges in order {1,2} {1,3} {1,4} {2,3} {2,4} {3,4}.
const std::string kHead = "NAME : t\nTYPE : CVRP\nDIMENSION : 4\nEDGE_WEIGHT_TYPE : EUC_2D\n";
const std::string kCap = "CAPACITY : 7\n";
const std::string kCoords = "NODE_COORD_SECTION\n1 0 0\n2 3 0\n3 0 4\n4 3 4\n";
const std::string kDemand = "DEMAND_SECTION\n1 0\n2 1\n3 1\n4 1\n";
const std::string kScores = "NODE_SCORE_SECTION\n1 0\n2 5\n3 6\n4 10\n";
const std::vector<double> kDist = {3.0, 4.0, 5.0, 5.0, 4.0, 3.0};
// A CVRP file with one edge row; the caller adds EDGE_LIMIT.
const std::string kOpen = kHead + kCap + kCoords + kDemand;

// The parts joined, in one allocation (a + b + c in a loop makes temporaries).
std::string cat(std::initializer_list<std::string_view> parts) {
    std::string out;
    for (const auto part : parts) {
        out.append(part);
    }
    return out;
}

std::vector<double> scaled(double f) {
    std::vector<double> out;
    out.reserve(kDist.size());
    for (double d : kDist) {
        out.push_back(f * d);
    }
    return out;
}

const cptp::SolverOptions kQuiet = {
    {"time_limit", "30"},
    {"output_flag", "false"},
};

}  // namespace

TEST_CASE("TSPLIB edge rows: SCALE, explicit edges and node amounts", "[io][edge_rows]") {
    SECTION("r SCALE f: f times the distance, travel cost unchanged") {
        const auto prob = load_text(kHead + "EDGE_LIMIT : 10\n" + kCap + kCoords + kDemand +
                                    "EDGE_RESOURCE_SECTION\n1 SCALE 2\nEOF\n");
        REQUIRE(prob.num_edge_rows() == 1);
        REQUIRE(prob.edge_row(0).edge_amounts == scaled(2.0));
        REQUIRE(prob.edge_row(0).node_amounts == std::vector<double>(4, 0.0));
        REQUIRE(prob.edge_row(0).limit == 10.0);
        REQUIRE(prob.edge_costs() == kDist);
        REQUIRE(prob.capacity() == 7.0);
    }
    SECTION("r i j l: unlisted edges are 0, either order of i and j") {
        const auto prob = load_text(kHead + "EDGE_LIMIT : 5 7.5\n" + kCap + kCoords + kDemand +
                                    "EDGE_RESOURCE_SECTION\n1 SCALE 0\n2 1 4 3\n2 3 2 1.5\nEOF\n");
        REQUIRE(prob.num_edge_rows() == 2);
        REQUIRE(prob.edge_row(0).edge_amounts == std::vector<double>(6, 0.0));
        REQUIRE(prob.edge_row(1).edge_amounts == std::vector<double>{0.0, 0.0, 3.0, 1.5, 0.0, 0.0});
        REQUIRE(prob.edge_row(0).limit == 5.0);
        REQUIRE(prob.edge_row(1).limit == 7.5);
    }
    SECTION("NODE_AMOUNT_SECTION: one amount per row, the depot's kept") {
        const auto prob = load_text(kOpen + "EDGE_LIMIT : 5 1e17\nEDGE_RESOURCE_SECTION\n" +
                                    "1 SCALE 1\n2 SCALE 1\nNODE_AMOUNT_SECTION\n" +
                                    "1 0.5 0\n2 1 2\n3 0 3\n4 2 0\nEOF\n");
        REQUIRE(prob.edge_row(0).node_amounts == std::vector<double>{0.5, 1.0, 0.0, 2.0});
        REQUIRE(prob.edge_row(1).node_amounts == std::vector<double>{0.0, 2.0, 3.0, 0.0});
        REQUIRE(prob.edge_row(1).limit == cptp::kNoEdgeRowLimit);
    }
    SECTION("TRAVEL_COST_SCALE scales the cost, not the amounts") {
        const auto prob = load_text(kHead + "TRAVEL_COST_SCALE : 0.5\n" + kCap + kCoords + kDemand +
                                    "EDGE_LIMIT : 9\nEDGE_RESOURCE_SECTION\n1 SCALE 1\n");
        REQUIRE(prob.edge_costs() == scaled(0.5));
        REQUIRE(prob.edge_row(0).edge_amounts == kDist);
        // Without edge rows too.
        REQUIRE(
            load_text(kHead + "TRAVEL_COST_SCALE : 0\n" + kCap + kCoords + "EOF\n").edge_costs() ==
            std::vector<double>(6, 0.0));
    }
    SECTION("The keywords are read after a data section too (#200)") {
        const auto prob = load_text(kHead + kCap + kCoords + "EDGE_LIMIT : 4\n" + kDemand +
                                    "TRAVEL_COST_SCALE : 2\nEDGE_RESOURCE_SECTION\n1 2 3 1\n");
        REQUIRE(prob.edge_row(0).limit == 4.0);
        REQUIRE(prob.edge_costs() == scaled(2.0));
    }
    SECTION("A file without the keywords has no edge rows") {
        const auto prob = load_text(kOpen + "EOF\n");
        REQUIRE(prob.num_edge_rows() == 0);
        REQUIRE(prob.edge_costs() == kDist);
    }
}

TEST_CASE("TSPLIB edge rows: OPLib's COST_LIMIT and NODE_SCORE_SECTION", "[io][edge_rows]") {
    const std::string op =
        "NAME : op\nCOMMENT : an OPLib file\nTYPE : OP\nDIMENSION : 4\n"
        "COST_LIMIT : 10\nEDGE_WEIGHT_TYPE : EUC_2D\n" +
        kCoords + kScores + "DEPOT_SECTION\n 1\n -1\nEOF\n";
    const auto prob = load_text(op);
    // COST_LIMIT is one row of the distances, the travel costs nothing and
    // there is one zero-demand capacity row with no limit.
    REQUIRE(prob.num_edge_rows() == 1);
    REQUIRE(prob.edge_row(0).edge_amounts == kDist);
    REQUIRE(prob.edge_row(0).limit == 10.0);
    REQUIRE(prob.edge_costs() == std::vector<double>(6, 0.0));
    REQUIRE(prob.profits() == std::vector<double>{0.0, 5.0, 6.0, 10.0});
    REQUIRE(prob.num_capacities() == 1);
    REQUIRE(prob.capacity() == cptp::sep::kInfiniteCapacity);
    REQUIRE(prob.demands() == std::vector<double>(4, 0.0));

    // TRAVEL_COST_SCALE overrides COST_LIMIT's 0.
    REQUIRE(load_text("TRAVEL_COST_SCALE : 1\n" + op).edge_costs() == kDist);

    SECTION("It solves: node 4 alone within 10, every node within 14") {
        struct Case {
            std::string limit;
            double objective;
        };
        for (const auto& c : {Case{"10", -10.0}, Case{"14", -21.0}}) {
            INFO("COST_LIMIT " << c.limit);
            cptp::Model model;
            model.set_problem(
                load_text(cat({kHead, "COST_LIMIT : ", c.limit, "\n", kCoords, kScores, "EOF\n"})));
            const auto result = model.solve(kQuiet);
            REQUIRE(result.is_optimal());
            REQUIRE_THAT(result.objective, WithinAbs(c.objective, 1e-6));
        }
    }
}

TEST_CASE("TSPLIB edge rows: malformed header values name the line", "[io][edge_rows]") {
    const std::string body = kCap + kCoords + "EDGE_RESOURCE_SECTION\n1 SCALE 1\nEOF\n";
    rejects_text(kHead + "EDGE_LIMIT : 1 x\n" + body,
                 R"(line "EDGE_LIMIT : 1 x" has "x", not a number)");
    rejects_text(kHead + "EDGE_LIMIT : -1\n" + body,
                 R"(line "EDGE_LIMIT : -1" has a negative value)");
    rejects_text(kHead + "EDGE_LIMIT : inf\n" + body,
                 R"(line "EDGE_LIMIT : inf" has "inf", not a number)");
    rejects_text(kHead + "COST_LIMIT : 1 2\n" + kCoords + "EOF\n",
                 R"(line "COST_LIMIT : 1 2" is not "COST_LIMIT : value")");
    rejects_text(kHead + "EDGE_LIMIT : 1\nTRAVEL_COST_SCALE : -0.5\n" + body,
                 R"(line "TRAVEL_COST_SCALE : -0.5" has a negative value)");
    rejects_text(
        kHead + "TRAVEL_COST_SCALE : 1e308\n" + kCap + kCoords + "EOF\n",
        R"(line "TRAVEL_COST_SCALE : 1e308" gives edge {1, 2} the cost inf, which is not finite)");
    // Coordinates whose distance overflows: an error with the keys of #243,
    // which set the cost, and loaded as before without them.
    const std::string far = "DIMENSION : 2\nNODE_COORD_SECTION\n1 -1e200 0\n2 1e200 0\nEOF\n";
    const std::string far_message =
        "NODE_COORD_SECTION gives edge {1, 2} the distance inf, which is not finite";
    rejects_text("NAME : t\nCOST_LIMIT : 5\n" + far, far_message);
    rejects_text("NAME : t\nCAPACITY : 1\nTRAVEL_COST_SCALE : 2\n" + far, far_message);
    REQUIRE(std::isinf(load_text("NAME : t\nCAPACITY : 1\n" + far).edge_costs()[0]));
    for (const std::string key : {"EDGE_LIMIT", "COST_LIMIT", "TRAVEL_COST_SCALE"}) {
        INFO(key);
        // Given twice, also after a data section; without its colon.
        rejects_text(cat({kHead, key, " : 1\n", kCap, kCoords, key, " : 2\nEOF\n"}),
                     cat({"line \"", key, " : 2\" gives ", key, " a second time"}));
        rejects_text(cat({kHead, key, " 1\n", kCap, kCoords, "EOF\n"}),
                     cat({"line \"", key, " 1\" is not \"", key, " : value\""}));
    }
}

TEST_CASE("TSPLIB edge rows: malformed sections name the line", "[io][edge_rows]") {
    const std::string open = kOpen + "EDGE_LIMIT : 5 5\n";
    const auto rejects_lines = [&](const std::string& lines, const std::string& message) {
        rejects_text(open + "EDGE_RESOURCE_SECTION\n" + lines + "EOF\n", message);
    };
    for (const std::string line : {"1 SCALE", "1 2", "1 2 3", "1 SCALE 1 2", "1 2 3 4 5", "x 1 2 3",
                                   "1 x 2 3", "1 2 3 x", "1 SCALES 2", "1.5 2 3 1"}) {
        rejects_lines(line + "\n", "EDGE_RESOURCE_SECTION line \"" + line +
                                       R"(" is not "r SCALE f" or "r i j amount")");
    }
    rejects_lines("1 SCALE -1\n2 SCALE 1\n",
                  R"(EDGE_RESOURCE_SECTION line "1 SCALE -1" has a negative amount)");
    rejects_lines("1 SCALE 1\n2 1 2 -3\n",
                  R"(EDGE_RESOURCE_SECTION line "2 1 2 -3" has a negative amount)");
    rejects_lines("1 SCALE 1\n3 SCALE 1\n",
                  R"(EDGE_RESOURCE_SECTION line "3 SCALE 1" names row 3, EDGE_LIMIT has 2 values)");
    rejects_lines("0 1 2 1\n",
                  R"(EDGE_RESOURCE_SECTION line "0 1 2 1" names row 0, EDGE_LIMIT has 2 values)");
    rejects_lines("1 SCALE 1\n1 1 2 1\n2 SCALE 1\n",
                  R"(EDGE_RESOURCE_SECTION line "1 1 2 1" mixes SCALE and edge lines in row 1)");
    rejects_lines("1 1 2 1\n1 SCALE 1\n2 SCALE 1\n",
                  R"(EDGE_RESOURCE_SECTION line "1 SCALE 1" mixes SCALE and edge lines in row 1)");
    rejects_lines("1 SCALE 1\n1 SCALE 2\n2 SCALE 1\n",
                  R"(EDGE_RESOURCE_SECTION line "1 SCALE 2" gives row 1 a second SCALE)");
    rejects_lines(
        "1 SCALE 1e308\n2 SCALE 1\n",
        R"(EDGE_RESOURCE_SECTION line "1 SCALE 1e308" gives edge {1, 2} the amount inf, which is not finite and >= 0)");
    for (const std::string line : {"1 0 2 1", "1 1 5 1"}) {
        rejects_lines(line + "\n2 SCALE 1\n",
                      "EDGE_RESOURCE_SECTION line \"" + line + "\" has a node id outside 1..4");
    }
    rejects_lines(
        "1 2 2 1\n2 SCALE 1\n",
        R"(EDGE_RESOURCE_SECTION line "1 2 2 1" names no edge: its two nodes are the same)");
    rejects_lines("1 1 2 1\n1 2 1 3\n2 SCALE 1\n",
                  R"(EDGE_RESOURCE_SECTION line "1 2 1 3" repeats edge {1, 2} of row 1)");
    rejects_lines(
        "1 SCALE 1\n",
        R"(EDGE_RESOURCE_SECTION has no line for row 2 (a row of node amounts only is "2 SCALE 0"))");
    rejects_text(
        open + "EOF\n",
        R"(EDGE_RESOURCE_SECTION has no line for row 1 (a row of node amounts only is "1 SCALE 0"))");

    // NODE_AMOUNT_SECTION.
    const std::string rows = open + "EDGE_RESOURCE_SECTION\n1 SCALE 1\n2 SCALE 1\n";
    const auto rejects_amounts = [&](const std::string& lines, const std::string& message) {
        rejects_text(rows + "NODE_AMOUNT_SECTION\n" + lines + "EOF\n", message);
    };
    rejects_amounts("1 0 0\n2 1 -1\n3 0 0\n4 0 0\n",
                    R"(NODE_AMOUNT_SECTION line "2 1 -1" has a negative amount)");
    rejects_amounts("1 0 0\n2 0 0\n3 0 0\n5 0 0\n",
                    R"(NODE_AMOUNT_SECTION line "5 0 0" has node id 5, DIMENSION is 4)");
    rejects_amounts("1 0 0\n3 0 0\n2 0 0\n4 0 0\n",
                    R"(NODE_AMOUNT_SECTION line "3 0 0" has node id 3, expected 2)");
    rejects_amounts("1 0 0\n2 0\n3 0 0\n4 0 0\n",
                    R"(NODE_AMOUNT_SECTION line "2 0" has 1 amounts, there are 2 edge rows)");
    rejects_amounts("1 0 0\n2 0 0\n3 0 0\n", "NODE_AMOUNT_SECTION has 3 lines, DIMENSION is 4");
    rejects_amounts("1 0 0\n2 0 0\n3 0 0\n4 0 0\n5 0 0\n",
                    R"(NODE_AMOUNT_SECTION line "5 0 0" has node id 5, DIMENSION is 4)");
    rejects_amounts("1 0 0\n2 x 0\n3 0 0\n4 0 0\n", R"(line "2 x 0" is not a keyword or data)");
}

TEST_CASE("TSPLIB edge rows: sections and keys that do not go together", "[io][edge_rows]") {
    const std::string op = kHead + kCoords + kScores;
    rejects_text(kOpen + "EDGE_RESOURCE_SECTION\n1 SCALE 1\nEOF\n",
                 "EDGE_RESOURCE_SECTION without EDGE_LIMIT");
    rejects_text(kOpen + "NODE_AMOUNT_SECTION\n1 0\n2 0\n3 0\n4 0\nEOF\n",
                 "NODE_AMOUNT_SECTION without EDGE_LIMIT or COST_LIMIT");
    rejects_text("COST_LIMIT : 5\nEDGE_LIMIT : 5\n" + op, "both COST_LIMIT and EDGE_LIMIT");
    rejects_text("COST_LIMIT : 5\n" + op + "EDGE_RESOURCE_SECTION\n1 SCALE 1\n",
                 "both COST_LIMIT and EDGE_RESOURCE_SECTION (COST_LIMIT's row is the distances)");
    rejects_text("COST_LIMIT : 5\n" + op + "PROFIT_SECTION\n1 0\n2 1\n3 1\n4 1\n",
                 "both PROFIT_SECTION and NODE_SCORE_SECTION");
    rejects_text("COST_LIMIT : 5\n" + op + "NODE_WEIGHT_SECTION\n0 -1 -1 -1\n",
                 "both NODE_SCORE_SECTION and NODE_WEIGHT_SECTION");
    rejects_text("COST_LIMIT : 5\n" + kHead + kCoords + "NODE_SCORE_SECTION\n1 0\n2 5\nEOF\n",
                 "NODE_SCORE_SECTION has 2 values, DIMENSION is 4");
    // Its ids run 1..n in order: a swap, a repeat or one past n is an error.
    const std::string score_head = "COST_LIMIT : 5\n" + kHead + kCoords + "NODE_SCORE_SECTION\n";
    rejects_text(score_head + "1 0\n3 6\n2 5\n4 10\nEOF\n",
                 R"(NODE_SCORE_SECTION line "3 6" has node id 3, expected 2)");
    rejects_text(score_head + "1 0\n2 5\n2 6\n4 10\nEOF\n",
                 R"(NODE_SCORE_SECTION line "2 6" has node id 2, expected 3)");
    rejects_text(score_head + "1 0\n2 5\n3 6\n9 10\nEOF\n",
                 R"(NODE_SCORE_SECTION line "9 10" has node id 9, expected 4)");

    // CAPACITY may be missing only with edge rows and no demands.
    rejects_text(kHead + kCoords + kScores + "EOF\n", "missing CAPACITY");
    rejects_text("COST_LIMIT : 5\n" + op + kDemand + "EOF\n", "missing CAPACITY");
    const auto no_cap =
        load_text(kHead + "EDGE_LIMIT : 5\n" + kCoords + "EDGE_RESOURCE_SECTION\n1 SCALE 1\nEOF\n");
    REQUIRE(no_cap.capacity() == cptp::sep::kInfiniteCapacity);
    REQUIRE(no_cap.edge_costs() == kDist);
}

TEST_CASE("TSPLIB edge rows: coordinates give EUC_2D distances only", "[io][edge_rows]") {
    const std::string tail = "DIMENSION : 4\n" + kCap + kCoords + "EOF\n";
    for (const std::string type : {"ATT", "GEO", "CEIL_2D", "MAN_2D", "EUC_3D"}) {
        rejects_text(cat({"NAME : t\nEDGE_WEIGHT_TYPE : ", type, "\n", tail}),
                     cat({"EDGE_WEIGHT_TYPE ", type,
                          " is not supported with NODE_COORD_SECTION (EUC_2D only)"}));
    }
    // EUC_2D or no type: rounded Euclidean distances.
    REQUIRE(load_text("NAME : t\nEDGE_WEIGHT_TYPE : EUC_2D\n" + tail).edge_costs() == kDist);
    REQUIRE(load_text("NAME : t\n" + tail).edge_costs() == kDist);
    // Explicit weights take any type, as before.
    const auto explicit_weights =
        load_text("NAME : t\nEDGE_WEIGHT_TYPE : EXPLICIT\nEDGE_WEIGHT_FORMAT : LOWER_ROW\n" +
                  std::string("DIMENSION : 3\n") + kCap + "EDGE_WEIGHT_SECTION\n1\n2 3\nEOF\n");
    REQUIRE(explicit_weights.edge_costs() == std::vector<double>{1.0, 2.0, 3.0});
}

TEST_CASE("TSPLIB edge rows: a misspelt section name is an error", "[io][edge_rows]") {
    const std::string open = kOpen + "EDGE_LIMIT : 5\n";
    for (const std::string_view name :
         {"EDGE_RESOURCES_SECTION", "NODE_AMOUNTS_SECTION", "NODE_SCORES_SECTION"}) {
        rejects_text(cat({open, name, "\n1 SCALE 1\nEOF\n"}),
                     cat({"unknown section \"", name, "\""}));
    }
    REQUIRE_THROWS_AS(load_text(open + "EDGE_RESOURCE_SECTON\n1 SCALE 1\nEOF\n"),
                      std::runtime_error);
    // A section name with text after it, or a line naming one.
    rejects_text(open + "EDGE_RESOURCE_SECTION x\n1 SCALE 1\nEOF\n",
                 R"(section line "EDGE_RESOURCE_SECTION x" has text after its name)");
    for (const std::string_view line : {"EDGE_RESOURCE section", "node amount section"}) {
        rejects_text(cat({kHead, "EDGE_LIMIT : 5\n", line, "\n", kCap, kCoords, "EOF\n"}),
                     cat({"line \"", line, "\" names a section, but is not its section line"}));
    }
}
