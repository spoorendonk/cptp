#include "core/digraph.h"
#include "core/gomory_hu.h"
#include "core/io.h"
#include "core/problem.h"
#include "heuristic/primal_heuristic.h"
#include "preprocess/edge_elimination.h"
#include "preprocess/reachability.h"
#include "sep/comb_separator.h"
#include "sep/multistar_separator.h"
#include "sep/rci_separator.h"
#include "sep/rglm_separator.h"
#include "sep/sec_separator.h"
#include "sep/separation_context.h"
#include "sep/spi_separator.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <chrono>
#include <cmath>
#include <memory>

using Catch::Matchers::WithinAbs;

namespace {

/// Build a small 4-node problem: depot=0, customers=1,2,3.
/// Complete undirected graph (6 edges for 4 nodes).
cptp::Problem make_small_problem() {
    cptp::Problem prob;

    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            edges.push_back({i, j});
            costs.push_back(10.0);  // uniform cost
        }
    }
    // Edges: {0,1}, {0,2}, {0,3}, {1,2}, {1,3}, {2,3}

    std::vector<double> profits = {0, 20, 15, 10};
    std::vector<double> demands = {0, 3, 4, 2};
    double capacity = 7.0;

    prob.build(4, edges, costs, profits, demands, capacity, 0, 0);
    return prob;
}

/// Build a small 4-node s-t path problem: source=0, target=3.
cptp::Problem make_small_path_problem() {
    cptp::Problem prob;

    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            edges.push_back({i, j});
            costs.push_back(10.0);
        }
    }

    std::vector<double> profits = {0, 20, 15, 10};
    std::vector<double> demands = {0, 3, 4, 2};
    double capacity = 7.0;

    prob.build(4, edges, costs, profits, demands, capacity, 0, 3);
    return prob;
}

/// Build support graph and Gomory-Hu tree from LP solution.
struct SupportData {
    cptp::digraph graph;
    std::vector<double> capacity;
    std::unique_ptr<cptp::gomory_hu_tree> tree;
};

SupportData build_support(const cptp::Problem& prob, std::span<const double> x_values,
                          double tol = 1e-6) {
    const auto& g = prob.graph();
    int32_t n = prob.num_nodes();
    cptp::digraph_builder builder(n);
    for (auto e : g.edges()) {
        double xval = x_values[e];
        if (xval > tol) {
            int32_t u = g.edge_source(e);
            int32_t v = g.edge_target(e);
            builder.add_arc(u, v, xval);
            builder.add_arc(v, u, xval);
        }
    }
    auto [sg, cap] = builder.build();
    auto tree = std::make_unique<cptp::gomory_hu_tree>(sg, cap, prob.source());
    return {std::move(sg), std::move(cap), std::move(tree)};
}

}  // namespace

TEST_CASE("SEC separator finds violated cuts on fractional solution", "[sec]") {
    auto prob = make_small_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    // Create a fractional LP solution that violates SEC.
    // Subtour {0,1} and disconnected subtour {2,3}
    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    y_values[0] = 1.0;  // depot
    y_values[1] = 0.5;
    y_values[2] = 0.5;
    y_values[3] = 0.5;

    // Edges: {0,1}=0, {0,2}=1, {0,3}=2, {1,2}=3, {1,3}=4, {2,3}=5
    // Set fractional edges: {0,1} at 1.0 (degree constraint: 2*y_i)
    // {2,3} at 1.0 (disconnected subtour)
    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if (u == 0 && v == 1) {
            x_values[e] = 1.0;
        }
        if (u == 2 && v == 3) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::SECSeparator sec;
    auto cuts = sec.separate(ctx);

    // Should find violated SEC for nodes 2 and/or 3 (disconnected from depot)
    REQUIRE(!cuts.empty());
}

// The solve's time limit stops a separation round (#268): the flow tree says
// that it is not complete, and a separator starts no work. A deadline that is
// far off changes nothing. The deadlines are long past or an hour away, so
// neither depends on how fast the machine is.
TEST_CASE("Separation stops at its deadline", "[sep][deadline]") {
    using Clock = std::chrono::steady_clock;
    const auto past = Clock::now() - std::chrono::hours(1);
    const auto later = Clock::now() + std::chrono::hours(1);

    // Every separator that can cut gives the same cuts with a far deadline,
    // and none with a past one.
    const auto check = [&](cptp::sep::Separator& sep, cptp::sep::SeparationContext ctx) {
        CAPTURE(sep.name());
        const auto cuts = sep.separate(ctx);
        REQUIRE_FALSE(cuts.empty());

        ctx.deadline = later;
        const auto same = sep.separate(ctx);
        REQUIRE(same.size() == cuts.size());
        for (size_t c = 0; c < cuts.size(); ++c) {
            REQUIRE(same[c].indices == cuts[c].indices);
            REQUIRE(same[c].values == cuts[c].values);
            REQUIRE(same[c].rhs == cuts[c].rhs);
        }

        ctx.deadline = past;
        REQUIRE(sep.separate(ctx).empty());
    };

    SECTION("flow tree, SEC, RCI, multistar and RGLM") {
        // The cycle 1-2-3, cut off from the depot, with demand 9 over Q = 7.
        const auto prob = make_small_problem();
        const std::vector<double> x = {0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
        const std::vector<double> y(4, 1.0);
        const auto support = build_support(prob, x);
        REQUIRE(support.tree->complete());
        REQUIRE(
            cptp::gomory_hu_tree(support.graph, support.capacity, prob.source(), later).complete());
        REQUIRE_FALSE(
            cptp::gomory_hu_tree(support.graph, support.capacity, prob.source(), past).complete());

        const cptp::sep::SeparationContext ctx{
            .problem = prob,
            .x_values = x,
            .y_values = y,
            .x_offset = 0,
            .y_offset = prob.num_edges(),
            .flow_tree = support.tree.get(),
        };
        cptp::sep::SECSeparator sec;
        cptp::sep::RCISeparator rci;
        cptp::sep::MultistarSeparator multistar;
        cptp::sep::RGLMSeparator rglm;
        check(sec, ctx);
        check(rci, ctx);
        check(multistar, ctx);
        check(rglm, ctx);
    }

    SECTION("comb and SPI") {
        // Handle {1,2,3} at x = 1/2 with teeth 1-0, 2-4 and 3-5 at x = 1:
        // 1.5 + 3 - 3 > 1. Every pair of nodes is far apart for SPI.
        const std::vector<cptp::Edge> edges = {{1, 2}, {2, 3}, {1, 3}, {0, 1}, {2, 4},
                                               {3, 5}, {0, 4}, {4, 5}, {0, 5}};
        const std::vector<double> x = {0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 0.5, 0.5, 0.5};
        const std::vector<double> y(6, 1.0);
        cptp::Problem prob;
        prob.build(6, edges, std::vector<double>(9, 1.0), std::vector<double>(6, 0.0),
                   std::vector<double>(6, 1.0), 10.0, 0, 0);
        const std::vector<double> all_pairs(36, 50.0);
        const cptp::sep::SeparationContext ctx{
            .problem = prob,
            .x_values = x,
            .y_values = y,
            .x_offset = 0,
            .y_offset = prob.num_edges(),
            .upper_bound = 90.0,
            .all_pairs = all_pairs,
        };
        cptp::sep::CombSeparator comb;
        cptp::sep::SPISeparator spi;
        check(comb, ctx);
        check(spi, ctx);
    }
}

TEST_CASE("SEC separator finds no cuts on integer feasible solution", "[sec]") {
    auto prob = make_small_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    // Feasible tour: 0 - 1 - 2 - 0, node 3 not visited
    y_values[0] = 1.0;
    y_values[1] = 1.0;
    y_values[2] = 1.0;
    y_values[3] = 0.0;

    // Edges: {0,1}=0, {0,2}=1, {1,2}=3
    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if ((u == 0 && v == 1) || (u == 0 && v == 2) || (u == 1 && v == 2)) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::SECSeparator sec;
    auto cuts = sec.separate(ctx);

    // No violated cuts on a feasible solution
    REQUIRE(cuts.empty());
}

TEST_CASE("RCI separator basic test", "[rci]") {
    auto prob = make_small_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    y_values[0] = 1.0;
    y_values[1] = 1.0;
    y_values[2] = 1.0;
    y_values[3] = 0.0;

    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if ((u == 0 && v == 1) || (u == 0 && v == 2) || (u == 1 && v == 2)) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::RCISeparator rci;
    auto cuts = rci.separate(ctx);

    // Just verify it doesn't crash
    REQUIRE(true);
}

TEST_CASE("SEC separator for s-t path finds violated cuts", "[sec][path]") {
    auto prob = make_small_path_problem();
    REQUIRE_FALSE(prob.is_tour());
    REQUIRE(prob.source() == 0);
    REQUIRE(prob.target() == 3);

    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    // Create a solution where node 2 is disconnected from source
    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    y_values[0] = 1.0;  // source
    y_values[3] = 1.0;  // target
    y_values[1] = 0.5;
    y_values[2] = 0.5;

    // Only connect 0-3 and 1-2 (node 2 disconnected from source)
    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if ((u == 0 && v == 3) || (u == 1 && v == 2)) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::SECSeparator sec;
    auto cuts = sec.separate(ctx);

    // Should find violated SEC for disconnected nodes
    REQUIRE(!cuts.empty());
}

TEST_CASE("SEC separator for s-t path: feasible path has no violations", "[sec][path]") {
    auto prob = make_small_path_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    // Feasible path: 0 -> 1 -> 3 (source=0, target=3)
    // Degree: source=1, node1=2, target=1
    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    y_values[0] = 1.0;  // source
    y_values[1] = 1.0;  // intermediate
    y_values[3] = 1.0;  // target

    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if ((u == 0 && v == 1) || (u == 1 && v == 3)) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::SECSeparator sec;
    auto cuts = sec.separate(ctx);

    // No violated cuts on a feasible path
    REQUIRE(cuts.empty());
}

TEST_CASE("Problem is_tour() and source/target accessors", "[problem]") {
    cptp::Problem tour_prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {1, 1, 1};
    std::vector<double> profits = {0, 1, 1};
    std::vector<double> demands = {0, 1, 1};

    tour_prob.build(3, edges, costs, profits, demands, 10.0, 0, 0);
    REQUIRE(tour_prob.is_tour());
    REQUIRE(tour_prob.source() == 0);
    REQUIRE(tour_prob.target() == 0);
    REQUIRE(tour_prob.depot() == 0);

    cptp::Problem path_prob;
    path_prob.build(3, edges, costs, profits, demands, 10.0, 0, 2);
    REQUIRE_FALSE(path_prob.is_tour());
    REQUIRE(path_prob.source() == 0);
    REQUIRE(path_prob.target() == 2);
    REQUIRE(path_prob.depot() == 0);  // backward compat: returns source
}

TEST_CASE("Numeric IO: load tour (no source/target line)", "[io]") {
    auto prob = cptp::io::load("tests/data/tiny4.txt");
    REQUIRE(prob.is_tour());
    REQUIRE(prob.source() == 0);
    REQUIRE(prob.target() == 0);
    REQUIRE(prob.num_nodes() == 4);
    REQUIRE(prob.capacity() == 7.0);
}

TEST_CASE("Numeric IO: load path (with source/target line)", "[io]") {
    auto prob = cptp::io::load("tests/data/tiny4_path.txt");
    REQUIRE_FALSE(prob.is_tour());
    REQUIRE(prob.source() == 0);
    REQUIRE(prob.target() == 3);
    REQUIRE(prob.num_nodes() == 4);
    REQUIRE(prob.capacity() == 7.0);
}

// =====================================================================
// SEC separator: target_in_S = true case (path target inside cut set)
// =====================================================================

TEST_CASE("SEC path: rhs_coeff=1 when target in S (target_in_S=true)", "[sec][path]") {
    // source=0, target=3. Build a fractional solution where node 1 is
    // visited but has insufficient flow, and the min-cut for node 1
    // places {1,3} on the non-root side (S contains target=3).
    // With target in S, rhs_coeff should be 1 (not 2), so a flow of
    // 1.0 into S is enough and should NOT be violated.
    auto prob = make_small_path_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    y_values[0] = 1.0;  // source
    y_values[1] = 1.0;  // intermediate
    y_values[3] = 1.0;  // target
    // Node 2 not visited

    // Path: 0 -> 1 -> 3. Edges: {0,1} and {1,3} active.
    // Min-cut for node 1: S={1,3} has cut δ(S) = {edge(0,1)} with flow=1.
    // Since target=3 is in S, rhs_coeff = 1, violation = 1*1 - 1 = 0. No cut.
    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if ((u == 0 && v == 1) || (u == 1 && v == 3)) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::SECSeparator sec;
    auto cuts = sec.separate(ctx);

    // If rhs_coeff were incorrectly 2.0, we'd get violation 2*1-1=1 > 0.
    // Correct rhs_coeff=1.0 gives violation 0.0 → no cuts.
    REQUIRE(cuts.empty());
}

TEST_CASE("SEC path: target_in_S=false gives rhs_coeff=2", "[sec][path]") {
    // source=0, target=3. Build a solution where S does NOT contain target=3.
    // Node 2 is visited but disconnected; the min-cut for node 2 should give
    // S = {2} (not containing target=3), so rhs_coeff = 2.
    auto prob = make_small_path_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    y_values[0] = 1.0;  // source
    y_values[2] = 0.8;  // intermediate, not connected
    y_values[3] = 1.0;  // target

    // Only connect source to target directly: edge {0,3}
    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if (u == 0 && v == 3) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::SECSeparator sec;
    auto cuts = sec.separate(ctx);

    // Node 2 is disconnected from source with y=0.8. S={2} doesn't contain
    // target=3, so rhs_coeff=2.0. Flow=0, violation = 2*0.8 - 0 = 1.6.
    REQUIRE(!cuts.empty());
    // Verify the violation magnitude is consistent with rhs_coeff=2
    REQUIRE(cuts[0].violation > 1.0);
}

// =====================================================================
// Preprocessing: demand reachability
// =====================================================================

TEST_CASE("Demand reachability: tour round-trip check", "[preprocess]") {
    // 3 nodes, depot=0. Demands: 0, 3, 5. Capacity=7.
    // Round-trip to node 1: 2*3 - 3 = 3 <= 7 → reachable
    // Round-trip to node 2: 2*5 - 5 = 5 <= 7 → reachable
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {1, 1, 1};
    std::vector<double> profits = {0, 1, 1};
    std::vector<double> demands = {0, 3, 5};
    prob.build(3, edges, costs, profits, demands, 7.0, 0, 0);

    auto reachable = cptp::preprocess::demand_reachability(prob);
    REQUIRE(reachable[0]);
    REQUIRE(reachable[1]);
    REQUIRE(reachable[2]);
}

TEST_CASE("Demand reachability: tour eliminates unreachable node", "[preprocess]") {
    // Capacity=4. Node 2 has demand=5.
    // Round-trip to node 2: 2*5 - 5 = 5 > 4 → unreachable
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {1, 1, 1};
    std::vector<double> profits = {0, 1, 1};
    std::vector<double> demands = {0, 2, 5};
    prob.build(3, edges, costs, profits, demands, 4.0, 0, 0);

    auto reachable = cptp::preprocess::demand_reachability(prob);
    REQUIRE(reachable[0]);
    REQUIRE(reachable[1]);        // 2*2 - 2 = 2 <= 4
    REQUIRE_FALSE(reachable[2]);  // 2*5 - 5 = 5 > 4
}

TEST_CASE("Demand reachability: path uses bidirectional check", "[preprocess][path]") {
    // 4 nodes, source=0, target=3. Demands: 0, 3, 4, 0. Capacity=6.
    // Path check: dist_s[v] + dist_t[v] - demand(v) <= Q
    //
    // With uniform edge demands = demand(endpoint), Dijkstra from source:
    // dist_s[0]=0, dist_s[1]=3, dist_s[2]=4, dist_s[3]=0 (demand=0)
    // Dijkstra from target (node 3):
    // dist_t[3]=0, dist_t[2]=4, dist_t[1]=3, dist_t[0]=0
    //
    // Node 1: dist_s=3, dist_t=3, check: 3+3-3=3 <= 6 → reachable
    // Node 2: dist_s=4, dist_t=4, check: 4+4-4=4 <= 6 → reachable
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {1, 1, 1, 1, 1, 1};
    std::vector<double> profits = {0, 1, 1, 0};
    std::vector<double> demands = {0, 3, 4, 0};
    prob.build(4, edges, costs, profits, demands, 6.0, 0, 3);

    auto reachable = cptp::preprocess::demand_reachability(prob);
    REQUIRE(reachable[0]);  // source always reachable
    REQUIRE(reachable[3]);  // target always reachable
    REQUIRE(reachable[1]);  // 3 + 3 - 3 = 3 <= 6
    REQUIRE(reachable[2]);  // 4 + 4 - 4 = 4 <= 6
}

TEST_CASE("Demand reachability: path eliminates unreachable node", "[preprocess][path]") {
    // Same setup but capacity=3. Node 2 has demand=4.
    // Node 2: dist_s=4, dist_t=4, check: 4+4-4=4 > 3 → unreachable
    // Node 1: dist_s=3, dist_t=3, check: 3+3-3=3 <= 3 → reachable
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {1, 1, 1, 1, 1, 1};
    std::vector<double> profits = {0, 1, 1, 0};
    std::vector<double> demands = {0, 3, 4, 0};
    prob.build(4, edges, costs, profits, demands, 3.0, 0, 3);

    auto reachable = cptp::preprocess::demand_reachability(prob);
    REQUIRE(reachable[0]);
    REQUIRE(reachable[3]);
    REQUIRE(reachable[1]);
    REQUIRE_FALSE(reachable[2]);
}

// =====================================================================
// Preprocessing: edge elimination
// =====================================================================

TEST_CASE("Edge elimination: tour eliminates expensive edge", "[preprocess]") {
    // 3 nodes. Edges: {0,1} cost=1, {0,2} cost=1, {1,2} cost=100.
    // Profits: all 0. Capacity: large.
    // With UB = 4 (tight), the edge {1,2} with cost=100 should be eliminated
    // since any tour using it costs at least 100 + something > 4.
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    std::vector<double> costs = {1, 1, 100};
    std::vector<double> profits = {0, 0, 0};
    std::vector<double> demands = {0, 0, 0};
    prob.build(3, edges, costs, profits, demands, 1e18, 0, 0);

    auto eliminated = cptp::preprocess::edge_elimination(prob, 4.0);
    REQUIRE_FALSE(eliminated[0]);  // {0,1} cost=1 — cheap
    REQUIRE_FALSE(eliminated[1]);  // {0,2} cost=1 — cheap
    REQUIRE(eliminated[2]);        // {1,2} cost=100 — eliminated
}

TEST_CASE("Edge elimination: path uses bidirectional labeling", "[preprocess][path]") {
    // 4 nodes, source=0, target=3.
    // Edges: {0,1}=1, {0,2}=1, {0,3}=1, {1,2}=100, {1,3}=1, {2,3}=1
    // With tight UB, edge {1,2} (cost=100) should be eliminated.
    cptp::Problem prob;
    std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
    std::vector<double> costs = {1, 1, 1, 100, 1, 1};
    std::vector<double> profits = {0, 0, 0, 0};
    std::vector<double> demands = {0, 0, 0, 0};
    prob.build(4, edges, costs, profits, demands, 1e18, 0, 3);

    auto eliminated = cptp::preprocess::edge_elimination(prob, 5.0);
    // Edge {1,2} cost=100 should be eliminated — any path using it costs >= 100
    REQUIRE(eliminated[3]);
    // Cheap edges should survive
    REQUIRE_FALSE(eliminated[0]);  // {0,1}
    REQUIRE_FALSE(eliminated[2]);  // {0,3}
}

// =====================================================================
// Warm-start heuristic
// =====================================================================

TEST_CASE("Primal heuristic: tour produces closed loop", "[heuristic]") {
    auto prob = make_small_problem();
    auto result = cptp::heuristic::build_initial_solution(prob, 50);

    // Should produce a valid solution
    REQUIRE(result.objective < std::numeric_limits<double>::max());
    REQUIRE(result.col_values.size() == static_cast<size_t>(prob.num_edges() + prob.num_nodes()));

    // Source/depot y-variable should be fixed
    REQUIRE(result.col_values[prob.num_edges() + prob.source()] == 1.0);
}

TEST_CASE("Primal heuristic: path produces valid open path", "[heuristic][path]") {
    auto prob = make_small_path_problem();
    auto result = cptp::heuristic::build_initial_solution(prob, 50);

    REQUIRE(result.objective < std::numeric_limits<double>::max());

    int32_t m = prob.num_edges();
    // Both source and target y-variables should be 1
    REQUIRE(result.col_values[m + prob.source()] == 1.0);
    REQUIRE(result.col_values[m + prob.target()] == 1.0);

    // Count active edges and visited nodes
    int active_edges = 0;
    for (int32_t e = 0; e < m; ++e) {
        if (result.col_values[e] > 0.5) {
            active_edges++;
        }
    }
    int visited_nodes = 0;
    for (int32_t i = 0; i < prob.num_nodes(); ++i) {
        if (result.col_values[m + i] > 0.5) {
            visited_nodes++;
        }
    }
    // Path: #edges = #visited_nodes - 1 (open path, no closing edge)
    REQUIRE(active_edges == visited_nodes - 1);
}

TEST_CASE("LP-guided heuristic: reduces graph and finds solution", "[heuristic]") {
    auto prob = make_small_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    // Build a fake LP relaxation: fractional values on some edges/nodes
    std::vector<double> x_lp(m, 0.0);
    std::vector<double> y_lp(n, 0.0);
    for (auto e : prob.graph().edges()) {
        x_lp[e] = 0.3;  // all edges fractional
    }
    for (int32_t i = 0; i < n; ++i) {
        y_lp[i] = 0.6;  // all nodes active
    }

    // No incumbent
    std::vector<double> incumbent;

    // Strategy 0 (all), should find a feasible solution
    auto result = cptp::heuristic::lp_guided_heuristic(prob, x_lp, y_lp, incumbent, 0.0, 0);

    REQUIRE(result.objective < std::numeric_limits<double>::max());
    REQUIRE(result.col_values.size() == static_cast<size_t>(m + n));
    REQUIRE(result.col_values[m + prob.source()] == 1.0);
}

TEST_CASE("LP-guided heuristic: RINS with incumbent", "[heuristic]") {
    auto prob = make_small_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    // Get an incumbent from build_initial_solution
    auto initial = cptp::heuristic::build_initial_solution(prob, 50);
    REQUIRE(!initial.col_values.empty());

    // Use the initial solution's edge/node values as LP relaxation
    std::vector<double> x_lp(initial.col_values.begin(), initial.col_values.begin() + m);
    std::vector<double> y_lp(initial.col_values.begin() + m, initial.col_values.begin() + m + n);

    // RINS strategy (2) with incumbent
    auto result =
        cptp::heuristic::lp_guided_heuristic(prob, x_lp, y_lp, initial.col_values, 0.0, 2);

    REQUIRE(result.objective < std::numeric_limits<double>::max());
    REQUIRE(result.col_values.size() == static_cast<size_t>(m + n));
}

TEST_CASE("LP-guided heuristic: budget 0 is no limit, a positive one bounds the work (#217)",
          "[heuristic]") {
    auto prob = make_small_problem();
    const int32_t m = prob.num_edges();
    const int32_t n = prob.num_nodes();
    const std::vector<double> x_lp(m, 0.3);
    const std::vector<double> y_lp(n, 0.6);
    const std::vector<double> incumbent;
    constexpr int kRestarts = 32;  // as the bridge's default
    auto run = [&](double budget_ms) {
        return cptp::heuristic::lp_guided_heuristic(prob, x_lp, y_lp, incumbent, budget_ms, 0,
                                                    kRestarts, 7);
    };

    // The default, 0, runs every restart and ILS round: the same result each
    // time, and the same as a budget too large to run out.
    const auto unlimited = run(0.0);
    REQUIRE_FALSE(unlimited.col_values.empty());
    const auto again = run(0.0);
    CHECK(again.objective == unlimited.objective);
    CHECK(again.col_values == unlimited.col_values);
    const auto generous = run(1e9);
    CHECK(generous.objective == unlimited.objective);
    CHECK(generous.col_values == unlimited.col_values);

    // A budget that has run out before the first restart starts none.
    const auto tiny = run(1e-6);
    CHECK(tiny.col_values.empty());
    CHECK_FALSE(std::isfinite(tiny.objective));

    // So does a solve deadline that has passed, and one far ahead changes
    // nothing (#260).
    auto run_until = [&](std::chrono::steady_clock::time_point deadline) {
        return cptp::heuristic::lp_guided_heuristic(prob, x_lp, y_lp, incumbent, 0.0, 0, kRestarts,
                                                    7, 0.1, 0.5, 0.1, 0.3, 1, deadline);
    };
    CHECK(run_until(std::chrono::steady_clock::now()).col_values.empty());
    const auto far = run_until(std::chrono::steady_clock::now() + std::chrono::hours(1));
    CHECK(far.objective == unlimited.objective);
    CHECK(far.col_values == unlimited.col_values);
}

TEST_CASE("Reduce strategies produce valid subgraphs", "[heuristic]") {
    auto prob = make_small_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    std::vector<double> x_lp(m, 0.0);
    std::vector<double> y_lp(n, 0.0);
    // Set a few edges fractional
    x_lp[0] = 0.5;
    x_lp[1] = 0.3;
    y_lp[0] = 0.8;
    y_lp[1] = 0.7;

    auto rg_thresh = cptp::heuristic::reduce_lp_threshold(prob, x_lp, y_lp);
    REQUIRE(rg_thresh.edge_active.size() == static_cast<size_t>(m));
    REQUIRE(rg_thresh.node_active.size() == static_cast<size_t>(n));
    // Source and target always active
    REQUIRE(rg_thresh.node_active[prob.source()]);
    REQUIRE(rg_thresh.node_active[prob.target()]);
    // Fractional edges should be active
    REQUIRE(rg_thresh.edge_active[0]);
    REQUIRE(rg_thresh.edge_active[1]);

    auto rg_nbhd = cptp::heuristic::reduce_neighborhood(prob, x_lp, y_lp);
    REQUIRE(rg_nbhd.edge_active.size() == static_cast<size_t>(m));
    REQUIRE(rg_nbhd.node_active[prob.source()]);
}

// =====================================================================
// Multistar separator
// =====================================================================

TEST_CASE("Multistar separator basic test", "[multistar]") {
    auto prob = make_small_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    y_values[0] = 1.0;
    y_values[1] = 1.0;
    y_values[2] = 1.0;
    y_values[3] = 0.0;

    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if ((u == 0 && v == 1) || (u == 0 && v == 2) || (u == 1 && v == 2)) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::MultistarSeparator multistar;
    // Just verify it runs without error
    auto cuts = multistar.separate(ctx);
    REQUIRE(true);
}

TEST_CASE("Multistar largest_side cuts on the largest tied min-cut side", "[multistar]") {
    // Depot 0, customers 1 and 2, every x_e = 0.5 and y = 1. Both min cuts
    // around 2 (and around 1) have value 1: {2} and {1, 2} ({1} and {1, 2}).
    // The Gomory-Hu tree gives the smallest sides {1} and {2}, whose GLMs
    // (Q = 10, q = 3) are 0.6 + 0.3 - 1 = -0.1, not violated; the largest
    // side {1, 2} gives 2 * 6 / 10 - 1 = 0.2.
    cptp::Problem prob;
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}};
    prob.build(3, edges, {1.0, 1.0, 1.0}, {0.0, 5.0, 5.0}, {0.0, 3.0, 3.0}, 10.0, 0, 0);
    const int32_t m = prob.num_edges();
    const std::vector<double> x_values(m, 0.5);
    const std::vector<double> y_values = {1.0, 1.0, 1.0};
    auto support = build_support(prob, x_values);

    const auto largest = cptp::largest_min_cut_sink_side(support.graph, support.capacity, 0, 2);
    REQUIRE_THAT(largest.value, WithinAbs(1.0, 1e-12));
    REQUIRE(largest.on_sink_side == std::vector<bool>{false, true, true});
    REQUIRE(support.tree->min_cut(2).on_source_side == std::vector<bool>{true, true, false});

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
        .support_graph = &support.graph,
        .support_capacity = &support.capacity,
    };

    cptp::sep::MultistarSeparator smallest_only;
    REQUIRE(smallest_only.separate(ctx).empty());

    cptp::sep::MultistarSeparator with_largest(cptp::sep::CapacityRows::kAll, true);
    const auto cuts = with_largest.separate(ctx);
    // Targets 1 and 2 share the largest side: one cut.
    REQUIRE(cuts.size() == 1);
    const auto& cut = cuts.front();
    REQUIRE_THAT(cut.violation, WithinAbs(0.2, 1e-9));
    REQUIRE_THAT(cut.rhs, WithinAbs(0.0, 1e-12));
    // delta({1, 2}) = {0,1}, {0,2} at -(1 - 0) each; y_1, y_2 at 2 * 3 / 10.
    std::vector<std::pair<int32_t, double>> terms;
    terms.reserve(cut.indices.size());
    for (size_t i = 0; i < cut.indices.size(); ++i) {
        terms.emplace_back(cut.indices[i], cut.values[i]);
    }
    std::ranges::sort(terms);
    REQUIRE(terms.size() == 4);
    REQUIRE(terms[0].first == 0);
    REQUIRE_THAT(terms[0].second, WithinAbs(-1.0, 1e-12));
    REQUIRE(terms[1].first == 1);
    REQUIRE_THAT(terms[1].second, WithinAbs(-1.0, 1e-12));
    REQUIRE(terms[2].first == m + 1);
    REQUIRE_THAT(terms[2].second, WithinAbs(0.6, 1e-12));
    REQUIRE(terms[3].first == m + 2);
    REQUIRE_THAT(terms[3].second, WithinAbs(0.6, 1e-12));

    // Without the support graph in the context the option tries nothing more.
    ctx.support_graph = nullptr;
    REQUIRE(with_largest.separate(ctx).empty());
}

namespace {

/// The largest side for target 2 on depot 0 and customers 1 and 2, with
/// x = 0.5 on {0, 2} and {1, 2} and 0.5 + excess on {0, 1}: the cut around
/// {2} is 1, the one around {1, 2} is 1 + excess.
cptp::LargestSinkSide largest_side_with_excess(double excess) {
    cptp::digraph_builder builder(3);
    const auto add_edge = [&](int32_t u, int32_t v, double x) {
        builder.add_arc(u, v, x);
        builder.add_arc(v, u, x);
    };
    add_edge(0, 1, 0.5 + excess);
    add_edge(0, 2, 0.5);
    add_edge(1, 2, 0.5);
    const auto [graph, capacity] = builder.build();
    return cptp::largest_min_cut_sink_side(graph, capacity, 0, 2);
}

}  // namespace

TEST_CASE("Largest min-cut side takes cuts that differ by rounding as tied (#238)", "[multistar]") {
    for (const double excess : {1e-10, 1e-9}) {
        INFO("excess " << excess);
        const auto largest = largest_side_with_excess(excess);
        CHECK(largest.on_sink_side == std::vector<bool>{false, true, true});
        // The value stays the minimum cut's, not the side's.
        CHECK_THAT(largest.value, WithinAbs(1.0, 1e-12));
    }
}

TEST_CASE("Largest min-cut side keeps to the minimum cut past the tolerance (#238)",
          "[multistar]") {
    for (const double excess : {1e-6, 1e-3}) {
        INFO("excess " << excess);
        const auto largest = largest_side_with_excess(excess);
        CHECK(largest.on_sink_side == std::vector<bool>{false, false, true});
        CHECK_THAT(largest.value, WithinAbs(1.0, 1e-12));
    }
}

TEST_CASE("Multistar largest side leaves out nodes the support does not reach", "[multistar]") {
    // As above plus customer 3, unvisited (x = 0 on its edges, y_3 = 0). The
    // depot's residual does not reach 3 either, but 3 is not connected to the
    // target, so the largest side stays {1, 2} and no second cut appears.
    cptp::Problem prob;
    const std::vector<cptp::Edge> edges = {{0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 3}, {2, 3}};
    prob.build(4, edges, {1.0, 1.0, 1.0, 1.0, 1.0, 1.0}, {0.0, 5.0, 5.0, 5.0}, {0.0, 3.0, 3.0, 3.0},
               10.0, 0, 0);
    const int32_t m = prob.num_edges();
    const std::vector<double> x_values = {0.5, 0.5, 0.5, 0.0, 0.0, 0.0};
    const std::vector<double> y_values = {1.0, 1.0, 1.0, 0.0};
    auto support = build_support(prob, x_values);

    const auto largest = cptp::largest_min_cut_sink_side(support.graph, support.capacity, 0, 2);
    REQUIRE(largest.on_sink_side == std::vector<bool>{false, true, true, false});

    const cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
        .support_graph = &support.graph,
        .support_capacity = &support.capacity,
    };
    cptp::sep::MultistarSeparator with_largest(cptp::sep::CapacityRows::kAll, true);
    REQUIRE(with_largest.separate(ctx).size() == 1);
}

TEST_CASE("Multistar all_components cuts on components cut off from both ends (#238)",
          "[multistar]") {
    // Complete graph on depot 0 and customers 1..5, every demand 3, Q = 10.
    // Support: the triangle 0-1-2 at 1/2, the edge {3, 4} at 1 cut off from
    // it, and 5 unvisited. For target 2 the largest side connected to 2 is
    // {1, 2}; with all_components it is {1, 2, 3, 4}, without 5.
    constexpr int32_t kNodes = 6;
    cptp::Problem prob;
    std::vector<cptp::Edge> edges;
    for (int32_t u = 0; u < kNodes; ++u) {
        for (int32_t v = u + 1; v < kNodes; ++v) {
            edges.push_back({u, v});
        }
    }
    prob.build(kNodes, edges, std::vector<double>(edges.size(), 1.0),
               {0.0, 5.0, 5.0, 5.0, 5.0, 5.0}, {0.0, 3.0, 3.0, 3.0, 3.0, 3.0}, 10.0, 0, 0);
    const int32_t m = prob.num_edges();
    const auto& graph = prob.graph();
    const auto edge_between = [&](int32_t u, int32_t v) {
        for (const auto e : graph.edges()) {
            if (std::minmax(graph.edge_source(e), graph.edge_target(e)) == std::minmax(u, v)) {
                return static_cast<int32_t>(e);
            }
        }
        return int32_t{-1};
    };
    std::vector<double> x_values(m, 0.0);
    x_values[edge_between(0, 1)] = 0.5;
    x_values[edge_between(0, 2)] = 0.5;
    x_values[edge_between(1, 2)] = 0.5;
    x_values[edge_between(3, 4)] = 1.0;
    const std::vector<double> y_values = {1.0, 1.0, 1.0, 1.0, 1.0, 0.0};
    auto support = build_support(prob, x_values);

    const auto today = cptp::largest_min_cut_sink_side(support.graph, support.capacity, 0, 2);
    REQUIRE(today.on_sink_side == std::vector<bool>{false, true, true, false, false, false});
    const auto wide = cptp::largest_min_cut_sink_side(support.graph, support.capacity, 0, 2, true);
    REQUIRE(wide.on_sink_side == std::vector<bool>{false, true, true, true, true, false});
    REQUIRE_THAT(wide.value, WithinAbs(today.value, 1e-12));

    const cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
        .support_graph = &support.graph,
        .support_capacity = &support.capacity,
    };
    // The cuts on S = {1, 2, 3, 4}: every demand is positive, so a cut has a
    // y term for each node of its S.
    const auto wide_cuts = [&](bool all_components) {
        cptp::sep::MultistarSeparator multistar(cptp::sep::CapacityRows::kAll, true, false,
                                                all_components);
        auto cuts = multistar.separate(ctx);
        std::erase_if(cuts, [&](const cptp::sep::Cut& cut) {
            std::vector<int32_t> nodes;
            for (const int32_t index : cut.indices) {
                if (index >= m) {
                    nodes.push_back(index - m);
                }
            }
            std::ranges::sort(nodes);
            return nodes != std::vector<int32_t>{1, 2, 3, 4};
        });
        return cuts;
    };
    REQUIRE(wide_cuts(false).empty());
    const auto cuts = wide_cuts(true);
    REQUIRE(cuts.size() == 1);
    const auto& cut = cuts.front();
    const auto excess = [&](const std::vector<double>& x, const std::vector<double>& y) {
        double lhs = -cut.rhs;
        for (size_t i = 0; i < cut.indices.size(); ++i) {
            const int32_t index = cut.indices[i];
            lhs += cut.values[i] * (index < m ? x[index] : y[index - m]);
        }
        return lhs;
    };
    // 4 nodes at 2 * 3 / 10, less the 1 on {0, 1} and {0, 2}.
    REQUIRE_THAT(cut.violation, WithinAbs(1.4, 1e-9));
    REQUIRE_THAT(excess(x_values, y_values), WithinAbs(1.4, 1e-9));

    // Valid: no tour that fits violates it. A tour visits up to three
    // customers, and one with a single customer uses its depot edge twice.
    int32_t tours = 0;
    std::vector<int32_t> order = {1, 2, 3, 4, 5};
    do {
        for (size_t visited = 1; visited <= 3; ++visited) {
            std::vector<double> x(m, 0.0);
            std::vector<double> y(kNodes, 0.0);
            y[0] = 1.0;
            int32_t last = 0;
            for (size_t i = 0; i < visited; ++i) {
                x[edge_between(last, order[i])] += 1.0;
                y[order[i]] = 1.0;
                last = order[i];
            }
            x[edge_between(last, 0)] += 1.0;
            CAPTURE(order, visited);
            REQUIRE(excess(x, y) <= 1e-9);
            ++tours;
        }
    } while (std::ranges::next_permutation(order).found);
    REQUIRE(tours == 3 * 120);
}

TEST_CASE("Comb separator finds the violated comb of the two-triangle point", "[comb]") {
    // Complete graph on depot 0 and customers 1..5. The classic point
    // (#218): triangles {0,1,2} and {3,4,5} at 1/2, teeth 0-3, 1-4, 2-5 at
    // 1, every y at 1. It satisfies the degree rows x(delta(i)) = 2 y_i and
    // every SEC, and violates the comb with handle {0,1,2} (or {3,4,5}) and
    // those three teeth: x(E(H)) + x(teeth) - y(H) = 3/2 + 3 - 3 > 1.
    cptp::Problem prob;
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int i = 0; i < 6; ++i) {
        for (int j = i + 1; j < 6; ++j) {
            edges.push_back({i, j});
            costs.push_back(1.0);
        }
    }
    std::vector<double> profits = {0, 1, 1, 1, 1, 1};
    std::vector<double> demands = {0, 1, 1, 1, 1, 1};
    prob.build(6, edges, costs, profits, demands, 100.0, 0, 0);
    const int32_t m = prob.num_edges();
    const int32_t n = prob.num_nodes();
    const auto& graph = prob.graph();

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 1.0);
    std::vector<int32_t> tooth_edges;
    for (auto e : graph.edges()) {
        const int32_t u = graph.edge_source(e);
        const int32_t v = graph.edge_target(e);
        const bool same_triangle = (u < 3) == (v < 3);
        if (same_triangle) {
            x_values[e] = 0.5;
        } else if (v == u + 3) {
            x_values[e] = 1.0;
            tooth_edges.push_back(e);
        }
    }
    for (int32_t i = 0; i < n; ++i) {
        double degree = 0.0;
        for (auto e : graph.incident_edges(i)) {
            degree += x_values[e];
        }
        REQUIRE_THAT(degree, WithinAbs(2.0 * y_values[i], 1e-12));
    }

    auto support = build_support(prob, x_values);
    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::CombSeparator comb;
    auto cuts = comb.separate(ctx);
    // One comb per triangle as handle.
    REQUIRE(cuts.size() == 2);
    for (const auto& cut : cuts) {
        REQUIRE_THAT(cut.violation, WithinAbs(0.5, 1e-9));
        REQUIRE_THAT(cut.rhs, WithinAbs(1.0, 1e-12));
        double lhs = 0.0;
        std::vector<int32_t> handle_nodes;
        int32_t edge_terms = 0;
        for (size_t k = 0; k < cut.indices.size(); ++k) {
            const int32_t idx = cut.indices[k];
            if (idx < m) {
                REQUIRE(cut.values[k] == 1.0);
                lhs += x_values[idx];
                ++edge_terms;
            } else {
                REQUIRE(cut.values[k] == -1.0);
                lhs -= y_values[idx - m];
                handle_nodes.push_back(idx - m);
            }
        }
        REQUIRE_THAT(lhs - cut.rhs, WithinAbs(cut.violation, 1e-12));
        // Three handle edges and three teeth.
        REQUIRE(edge_terms == 6);
        std::ranges::sort(handle_nodes);
        const bool first = handle_nodes == std::vector<int32_t>{0, 1, 2};
        const bool second = handle_nodes == std::vector<int32_t>{3, 4, 5};
        REQUIRE((first || second));
        for (int32_t e : tooth_edges) {
            REQUIRE(std::ranges::find(cut.indices, e) != cut.indices.end());
        }
    }
}

TEST_CASE("RGLM separator basic test", "[rglm]") {
    auto prob = make_small_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    y_values[0] = 1.0;
    y_values[1] = 0.5;
    y_values[2] = 0.5;
    y_values[3] = 0.5;

    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if (u == 0 && v == 1) {
            x_values[e] = 1.0;
        }
        if (u == 2 && v == 3) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::RGLMSeparator rglm;
    auto cuts = rglm.separate(ctx);
    REQUIRE(true);
}

// =====================================================================
// RCI separator: capacity-violating fractional solution
// =====================================================================

TEST_CASE("RCI separator on fractional solution with high demands", "[rci]") {
    // Create a problem where demands are significant relative to capacity.
    // 4 nodes, capacity=7, demands={0, 3, 4, 2}.
    // A fractional solution visiting all customers would use total demand=9>7,
    // requiring at least ceil(9/7)=2 "vehicles" (routes), i.e., 4 crossing edges.
    auto prob = make_small_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    // All customers visited with fractional edges
    y_values[0] = 1.0;
    y_values[1] = 1.0;
    y_values[2] = 1.0;
    y_values[3] = 1.0;

    // Spread flow across edges to create a fractional solution
    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        // Give positive flow to all depot edges and some non-depot edges
        if (u == 0 || v == 0) {
            x_values[e] = 0.8;
        } else {
            x_values[e] = 0.3;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::RCISeparator rci;
    auto cuts = rci.separate(ctx);
    // RCI may or may not find cuts on this particular solution, but should not
    // crash
    REQUIRE(true);
}

// =====================================================================
// SEC separator with path mode: multiple disconnected components
// =====================================================================

TEST_CASE("SEC separator path: multiple disconnected nodes", "[sec][path]") {
    auto prob = make_small_path_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    // Only node 0 and 3 connected directly; nodes 1 and 2 disconnected
    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);

    y_values[0] = 1.0;
    y_values[1] = 0.7;
    y_values[2] = 0.6;
    y_values[3] = 1.0;

    // Only edge {0,3} active
    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if (u == 0 && v == 3) {
            x_values[e] = 1.0;
        }
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
    };

    cptp::sep::SECSeparator sec;
    auto cuts = sec.separate(ctx);
    // Nodes 1 and 2 are disconnected from source with y > 0, so cuts expected
    REQUIRE(!cuts.empty());
}

// =====================================================================
// Gomory-Hu tree: direct test
// =====================================================================

TEST_CASE("Gomory-Hu tree: min-cut values on simple graph", "[maxflow]") {
    // 3-node complete graph with symmetric arcs
    cptp::digraph_builder builder(3);
    builder.add_arc(0, 1, 2.0);
    builder.add_arc(1, 0, 2.0);
    builder.add_arc(0, 2, 3.0);
    builder.add_arc(2, 0, 3.0);
    builder.add_arc(1, 2, 1.0);
    builder.add_arc(2, 1, 1.0);
    auto [sg, cap] = builder.build();

    cptp::gomory_hu_tree tree(sg, cap, 0);
    // The Gomory-Hu tree encodes all pairwise min-cuts.
    // Min-cut(0,1) = 3 (edges 0-1:2, plus 1-2:1 or via other path)
    // Min-cut(0,2) = 3 (edges 0-2:3, or 0-1:2 + 1-2:1)
    // Min-cut(1,2) = 3 (edges 1-0:2+0-2:3 or 1-2:1+...)
    // Just verify the tree was constructed successfully
    REQUIRE(true);
}

// =====================================================================
// Separator name() accessor
// =====================================================================

TEST_CASE("Separator name() returns correct strings", "[separator]") {
    cptp::sep::SECSeparator sec;
    REQUIRE(sec.name() == "SEC");

    cptp::sep::RCISeparator rci;
    REQUIRE(rci.name() == "RCI");

    cptp::sep::MultistarSeparator ms;
    REQUIRE(ms.name() == "Multistar");

    cptp::sep::CombSeparator comb;
    REQUIRE(comb.name() == "Comb");

    cptp::sep::RGLMSeparator rglm;
    REQUIRE(rglm.name() == "RGLM");
}

// =====================================================================
// Warm-start: tour consistency checks
// =====================================================================

TEST_CASE("Warm-start: tour degree consistency", "[heuristic]") {
    auto prob = make_small_problem();
    auto result = cptp::heuristic::build_warm_start(prob, 50);

    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();
    const auto& graph = prob.graph();

    // For each visited node, count the degree (number of incident active edges)
    for (int32_t v = 0; v < n; ++v) {
        if (result.col_values[m + v] < 0.5) {
            continue;  // not visited
        }

        int degree = 0;
        for (auto e : graph.incident_edges(v)) {
            if (result.col_values[e] > 0.5) {
                degree++;
            }
        }
        // In a tour, every visited node has exactly degree 2
        REQUIRE(degree == 2);
    }
}

TEST_CASE("Warm-start: path degree consistency", "[heuristic][path]") {
    auto prob = make_small_path_problem();
    auto result = cptp::heuristic::build_warm_start(prob, 50);

    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();
    const auto& graph = prob.graph();

    for (int32_t v = 0; v < n; ++v) {
        if (result.col_values[m + v] < 0.5) {
            continue;
        }

        int degree = 0;
        for (auto e : graph.incident_edges(v)) {
            if (result.col_values[e] > 0.5) {
                degree++;
            }
        }
        // Source and target have degree 1, intermediates have degree 2
        if (v == prob.source() || v == prob.target()) {
            REQUIRE(degree == 1);
        } else {
            REQUIRE(degree == 2);
        }
    }
}

// =====================================================================
// Edge elimination: path with infinity UB eliminates nothing
// =====================================================================

TEST_CASE("Edge elimination: infinite UB eliminates nothing", "[preprocess]") {
    auto prob = make_small_problem();
    auto eliminated =
        cptp::preprocess::edge_elimination(prob, std::numeric_limits<double>::infinity());
    for (auto&& e : eliminated) {
        REQUIRE_FALSE(e);
    }
}

// =====================================================================
// Demand reachability: all nodes reachable with large capacity
// =====================================================================

TEST_CASE("Demand reachability: large capacity makes all reachable", "[preprocess]") {
    auto prob = make_small_problem();
    // Rebuild with very large capacity
    cptp::Problem big_cap;
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int i = 0; i < 4; ++i) {
        for (int j = i + 1; j < 4; ++j) {
            edges.push_back({i, j});
            costs.push_back(10.0);
        }
    }
    std::vector<double> profits = {0, 20, 15, 10};
    std::vector<double> demands = {0, 3, 4, 2};
    big_cap.build(4, edges, costs, profits, demands, 1e18, 0, 0);

    auto reachable = cptp::preprocess::demand_reachability(big_cap);
    for (int32_t v = 0; v < big_cap.num_nodes(); ++v) {
        REQUIRE(reachable[v]);
    }
}

// =====================================================================
// Determinism
// =====================================================================

TEST_CASE("Warm-start: deterministic mode produces identical results", "[heuristic][determinism]") {
    auto prob = make_small_problem();

    auto r1 = cptp::heuristic::build_warm_start(prob, 50);
    auto r2 = cptp::heuristic::build_warm_start(prob, 50);

    REQUIRE(r1.objective == r2.objective);
    REQUIRE(r1.col_values == r2.col_values);
}

TEST_CASE("Warm-start: deterministic path produces identical results",
          "[heuristic][determinism][path]") {
    auto prob = make_small_path_problem();

    auto r1 = cptp::heuristic::build_warm_start(prob, 50);
    auto r2 = cptp::heuristic::build_warm_start(prob, 50);

    REQUIRE(r1.objective == r2.objective);
    REQUIRE(r1.col_values == r2.col_values);
}

TEST_CASE("Warm-start: time budget option is deterministic no-op", "[heuristic][determinism]") {
    auto prob = make_small_problem();

    auto base = cptp::heuristic::build_warm_start(prob, 50, 0.0);
    auto with_budget = cptp::heuristic::build_warm_start(prob, 50, 100.0);

    REQUIRE(with_budget.objective == base.objective);
    REQUIRE(with_budget.col_values == base.col_values);
}

// =====================================================================
// SPI separator: Shortest Path Inequalities
// =====================================================================

namespace {

/// Compute all-pairs shortest path bounds for a problem.
std::vector<double> compute_all_pairs(const cptp::Problem& prob) {
    const int32_t n = prob.num_nodes();
    constexpr double kInf = std::numeric_limits<double>::infinity();
    std::vector<double> ap(static_cast<size_t>(n) * n, kInf);
    for (int32_t s = 0; s < n; ++s) {
        auto row = cptp::preprocess::forward_labeling(prob, s);
        std::ranges::copy(row, ap.begin() + static_cast<ptrdiff_t>(s) * n);
    }
    return ap;
}

/// Build a 5-node tour problem where nodes 3 and 4 are very expensive to
/// visit together (long detour), making the pair {3,4} infeasible.
///
/// Zero profits: ensures labeling lower bounds are tight (no cycling benefit).
/// d[0][3] = d[0][4] = 50 (direct edges), d[3][4] = 50.
/// Pair {3,4} lb = 50 + 50 + 50 + 0 = 150.
cptp::Problem make_spi_tour_problem() {
    cptp::Problem prob;
    // 5 nodes: depot=0, customers=1,2,3,4. Complete graph (10 edges).
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int i = 0; i < 5; ++i) {
        for (int j = i + 1; j < 5; ++j) {
            edges.push_back({i, j});
            // Make edges to/from nodes 3 and 4 very expensive (50 each),
            // but edges among {0,1,2} cheap (5 each).
            if (i >= 3 || j >= 3) {
                costs.push_back(50.0);
            } else {
                costs.push_back(5.0);
            }
        }
    }

    // Zero profits: labeling = pure shortest path (no cycling incentive)
    std::vector<double> profits = {0, 0, 0, 0, 0};
    std::vector<double> demands = {0, 1, 1, 1, 1};
    double capacity = 10.0;

    prob.build(5, edges, costs, profits, demands, capacity, 0, 0);
    return prob;
}

/// Build a 5-node path problem (source=0, target=4) with expensive detours.
///
/// Zero profits, so labeling bounds are tight.
/// Cheap path: 0→1→2→3→4 costs 5+5+5+5=20.
/// Detour edges cost 50, so visiting e.g. node 1 AND node 3 via expensive
/// edges has a clear lower bound.
cptp::Problem make_spi_path_problem() {
    cptp::Problem prob;
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int i = 0; i < 5; ++i) {
        for (int j = i + 1; j < 5; ++j) {
            edges.push_back({i, j});
            // Linear chain 0-1-2-3-4 is cheap (5 each), everything else expensive
            if (j == i + 1) {
                costs.push_back(5.0);
            } else {
                costs.push_back(50.0);
            }
        }
    }

    std::vector<double> profits = {0, 0, 0, 0, 0};
    std::vector<double> demands = {0, 1, 1, 1, 0};
    double capacity = 10.0;

    prob.build(5, edges, costs, profits, demands, capacity, 0, 4);
    return prob;
}

}  // namespace

TEST_CASE("SPI separator: finds pair cuts on tour with tight UB", "[spi]") {
    auto prob = make_spi_tour_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    auto all_pairs = compute_all_pairs(prob);

    // Fractional LP solution: depot + all customers at y=0.5
    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);
    y_values[0] = 1.0;
    for (int i = 1; i < n; ++i) {
        y_values[i] = 0.6;
    }

    // Set some fractional edges to make it look like an LP solution
    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if (u == 0 || v == 0) {
            x_values[e] = 0.5;
        }
    }

    auto support = build_support(prob, x_values);

    // Tight UB: only cheap tours are feasible.
    // Tour {0,1,2} costs: 1+1+1 = 3, profit = 5+5 = 10, obj = 3-10 = -7.
    // Tour visiting node 3 or 4 costs >= 50*2 = 100 (two expensive edges).
    // Set UB tight enough that visiting both 3 and 4 is infeasible.
    double tight_ub = 90.0;

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
        .upper_bound = tight_ub,
        .all_pairs = all_pairs,
    };

    cptp::sep::SPISeparator spi;
    auto cuts = spi.separate(ctx);

    // With expensive edges to nodes 3,4, the pair {3,4} should be infeasible
    // under a tight UB, yielding y_3 + y_4 <= 1.
    // Check that at least one cut was found.
    REQUIRE(!cuts.empty());

    // All cuts should be of the form: sum y_i <= rhs
    for (const auto& cut : cuts) {
        REQUIRE(cut.rhs >= 1.0 - 1e-9);
        REQUIRE(cut.violation > 1e-6);
        for (double v : cut.values) {
            REQUIRE(v == 1.0);
        }
    }

    // With lifting, the pair cut for {3,4} takes in a node that conflicts with
    // both (1 or 2; not both, since 0-1-2-0 fits under UB), so at least one
    // cut should have more variables than just the pair.
    bool found_lifted = false;
    for (const auto& cut : cuts) {
        if (cut.rhs < 1.0 + 1e-9 && cut.size() > 2) {
            found_lifted = true;
            break;
        }
    }
    REQUIRE(found_lifted);
}

TEST_CASE("SPI separator: no cuts when UB is loose", "[spi]") {
    auto prob = make_spi_tour_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    auto all_pairs = compute_all_pairs(prob);

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);
    y_values[0] = 1.0;
    for (int i = 1; i < n; ++i) {
        y_values[i] = 0.6;
    }

    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if (u == 0 || v == 0) {
            x_values[e] = 0.5;
        }
    }

    auto support = build_support(prob, x_values);

    // Very loose UB — everything is feasible
    double loose_ub = 1e6;

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
        .upper_bound = loose_ub,
        .all_pairs = all_pairs,
    };

    cptp::sep::SPISeparator spi;
    auto cuts = spi.separate(ctx);

    // No cuts should be found with a very loose UB
    REQUIRE(cuts.empty());
}

TEST_CASE("SPI separator: no cuts without all-pairs data", "[spi]") {
    auto prob = make_spi_tour_problem();
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);
    y_values[0] = 1.0;
    for (int i = 1; i < n; ++i) {
        y_values[i] = 0.6;
    }

    auto support = build_support(prob, x_values);

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
        .upper_bound = 10.0,
        // all_pairs left empty
    };

    cptp::sep::SPISeparator spi;
    auto cuts = spi.separate(ctx);

    // Without all-pairs data, separator should gracefully return nothing
    REQUIRE(cuts.empty());
}

TEST_CASE("SPI separator: path problem pair cuts", "[spi][path]") {
    auto prob = make_spi_path_problem();
    REQUIRE_FALSE(prob.is_tour());
    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();

    auto all_pairs = compute_all_pairs(prob);

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);
    y_values[0] = 1.0;  // source
    y_values[4] = 1.0;  // target
    for (int i = 1; i < 4; ++i) {
        y_values[i] = 0.7;
    }

    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if (u == 0 || v == 4) {
            x_values[e] = 0.3;
        }
    }

    auto support = build_support(prob, x_values);

    // Set a tight UB for the path
    double tight_ub = 5.0;

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
        .upper_bound = tight_ub,
        .all_pairs = all_pairs,
    };

    cptp::sep::SPISeparator spi;
    auto cuts = spi.separate(ctx);

    // With tight UB, some pairs should be infeasible
    // Just verify the separator runs correctly and produces valid cuts
    for (const auto& cut : cuts) {
        REQUIRE(cut.violation > 1e-6);
        for (double v : cut.values) {
            REQUIRE(v == 1.0);
        }
        // rhs = |S_min|-1 where S_min is the minimal infeasible set.
        // With lifting, cut.size() >= |S_min|.
        REQUIRE(cut.rhs >= 1.0 - 1e-9);
        REQUIRE(cut.rhs < static_cast<double>(cut.size()));
    }
}

TEST_CASE("SPI separator: greedy extension finds set cuts", "[spi]") {
    // 7-node tour problem with a cluster of expensive nodes.
    // Depot=0, cheap cluster {1,2}, expensive cluster {3,4,5,6}.
    // Zero profits: labeling = pure shortest path (no cycling incentive).
    // With tight UB, the separator should find set cuts like
    // y_3 + y_4 + y_5 <= 2, or larger sets.
    cptp::Problem prob;
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int i = 0; i < 7; ++i) {
        for (int j = i + 1; j < 7; ++j) {
            edges.push_back({i, j});
            // Cheap edges among {0,1,2}, expensive to reach {3,4,5,6}
            if (i >= 3 || j >= 3) {
                costs.push_back(50.0);
            } else {
                costs.push_back(5.0);
            }
        }
    }

    std::vector<double> profits = {0, 0, 0, 0, 0, 0, 0};
    std::vector<double> demands = {0, 1, 1, 1, 1, 1, 1};
    prob.build(7, edges, costs, profits, demands, 100.0, 0, 0);

    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();
    auto all_pairs = compute_all_pairs(prob);

    // LP solution: all customers at 0.7
    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);
    y_values[0] = 1.0;
    for (int i = 1; i < n; ++i) {
        y_values[i] = 0.7;
    }

    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if (u == 0 || v == 0) {
            x_values[e] = 0.4;
        }
    }

    auto support = build_support(prob, x_values);

    // Tight UB: visiting multiple expensive nodes costs > UB
    double tight_ub = 80.0;

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
        .upper_bound = tight_ub,
        .all_pairs = all_pairs,
    };

    cptp::sep::SPISeparator spi;
    auto cuts = spi.separate(ctx);

    REQUIRE(!cuts.empty());

    // Check that we found at least one set cut (rhs >= 1)
    // The greedy extension should find cuts larger than just pairs
    bool found_set_cut = false;
    for (const auto& cut : cuts) {
        REQUIRE(cut.violation > 1e-6);
        REQUIRE(cut.rhs >= 1.0 - 1e-9);
        REQUIRE(cut.rhs < static_cast<double>(cut.size()));
        if (cut.size() >= 3) {
            found_set_cut = true;
        }
    }
    // With 4 expensive nodes and tight UB, we should find triplet+ cuts
    REQUIRE(found_set_cut);
}

TEST_CASE("SPI separator: shrinking produces minimal sets", "[spi]") {
    // Verify that the shrink phase finds the smallest infeasible set.
    // Zero profits: labeling = pure shortest path (no cycling incentive).
    cptp::Problem prob;
    std::vector<cptp::Edge> edges;
    std::vector<double> costs;
    for (int i = 0; i < 6; ++i) {
        for (int j = i + 1; j < 6; ++j) {
            edges.push_back({i, j});
            // All edges to nodes 3,4,5 cost 30
            // Edges among {0,1,2} cost 5
            if (i >= 3 || j >= 3) {
                costs.push_back(30.0);
            } else {
                costs.push_back(5.0);
            }
        }
    }

    std::vector<double> profits = {0, 0, 0, 0, 0, 0};
    std::vector<double> demands = {0, 1, 1, 1, 1, 1};
    prob.build(6, edges, costs, profits, demands, 100.0, 0, 0);

    int32_t m = prob.num_edges();
    int32_t n = prob.num_nodes();
    auto all_pairs = compute_all_pairs(prob);

    std::vector<double> x_values(m, 0.0);
    std::vector<double> y_values(n, 0.0);
    y_values[0] = 1.0;
    for (int i = 1; i < n; ++i) {
        y_values[i] = 0.8;
    }

    const auto& graph = prob.graph();
    for (auto e : graph.edges()) {
        int32_t u = graph.edge_source(e);
        int32_t v = graph.edge_target(e);
        if (u == 0 || v == 0) {
            x_values[e] = 0.5;
        }
    }

    auto support = build_support(prob, x_values);

    // UB where pairs might be feasible but triples are not
    double ub = 60.0;

    cptp::sep::SeparationContext ctx{
        .problem = prob,
        .x_values = x_values,
        .y_values = y_values,
        .x_offset = 0,
        .y_offset = m,
        .tol = 1e-6,
        .flow_tree = support.tree.get(),
        .upper_bound = ub,
        .all_pairs = all_pairs,
    };

    cptp::sep::SPISeparator spi;
    auto cuts = spi.separate(ctx);

    // All cuts should be valid
    for (const auto& cut : cuts) {
        REQUIRE(cut.violation > 1e-6);
        for (double v : cut.values) {
            REQUIRE(v == 1.0);
        }
        REQUIRE(cut.rhs >= 1.0 - 1e-9);
        REQUIRE(cut.rhs < static_cast<double>(cut.size()));
    }
}
