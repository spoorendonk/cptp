// The O(1) edge lookup gives the edge a scan of the adjacency gives (#263).

#include "core/edge_index.h"
#include "core/problem.h"

#include <catch2/catch_test_macros.hpp>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace {

/// The first active edge to v in u's adjacency, or -1.
int32_t scan(const cptp::Graph& g, int32_t u, int32_t v, const std::vector<bool>& edge_active) {
    for (const int32_t e : g.incident_edges(u)) {
        if ((edge_active.empty() || edge_active[e]) && g.other_endpoint(e, u) == v) {
            return e;
        }
    }
    return -1;
}

cptp::Problem make_problem(int32_t n, const std::vector<cptp::Edge>& edges) {
    const std::vector<double> costs(edges.size(), 1.0);
    const std::vector<double> per_node(static_cast<size_t>(n), 1.0);
    cptp::Problem prob;
    prob.build(n, edges, costs, per_node, per_node, 1.0);
    return prob;
}

std::vector<cptp::Edge> complete_edges(int32_t n) {
    std::vector<cptp::Edge> edges;
    for (int32_t u = 0; u < n; ++u) {
        for (int32_t v = u + 1; v < n; ++v) {
            edges.push_back({u, v});
        }
    }
    return edges;
}

/// count random edges, those of a few pairs repeated, in no order.
std::vector<cptp::Edge> random_edges(std::mt19937& rng, int32_t n, int32_t count, bool parallel) {
    std::vector<cptp::Edge> edges;
    std::vector<bool> used(static_cast<size_t>(n) * static_cast<size_t>(n), false);
    while (static_cast<int32_t>(edges.size()) < count) {
        if (parallel && !edges.empty() && rng() % 2 == 0) {
            edges.push_back(edges[rng() % edges.size()]);
            continue;
        }
        const auto u = static_cast<int32_t>(rng() % static_cast<uint32_t>(n));
        const auto v = static_cast<int32_t>(rng() % static_cast<uint32_t>(n));
        const size_t pair =
            (static_cast<size_t>(u) * static_cast<size_t>(n)) + static_cast<size_t>(v);
        if (u < v && !used[pair]) {
            used[pair] = true;
            edges.push_back({u, v});
        }
    }
    return edges;
}

/// Compares every ordered pair, a node with itself included, without a mask,
/// with random ones, and with one that leaves no edge.
void check_all_pairs(const cptp::Problem& prob) {
    std::mt19937 rng(263);
    const auto m = static_cast<size_t>(prob.num_edges());
    std::vector<std::vector<bool>> masks = {{}, std::vector<bool>(m, false)};
    for (const uint32_t keep_of_ten : {2U, 7U}) {
        std::vector<bool> mask(m);
        for (size_t e = 0; e < m; ++e) {
            mask[e] = rng() % 10 < keep_of_ten;
        }
        masks.push_back(mask);
    }
    for (const auto& mask : masks) {
        int64_t differ = 0;
        for (int32_t u = 0; u < prob.num_nodes(); ++u) {
            for (int32_t v = 0; v < prob.num_nodes(); ++v) {
                if (prob.find_edge(u, v, mask) != scan(prob.graph(), u, v, mask)) {
                    ++differ;
                }
            }
        }
        CHECK(differ == 0);
    }
}

}  // namespace

TEST_CASE("Edge lookup matches a scan on a complete graph", "[edge_index]") {
    check_all_pairs(make_problem(60, complete_edges(60)));
}

TEST_CASE("Edge lookup matches a scan on a sparse graph", "[edge_index]") {
    std::mt19937 rng(1);
    check_all_pairs(make_problem(200, random_edges(rng, 200, 500, false)));
    check_all_pairs(make_problem(5, {}));
}

TEST_CASE("Edge lookup matches a scan with parallel edges", "[edge_index]") {
    std::mt19937 rng(2);
    check_all_pairs(make_problem(30, random_edges(rng, 30, 400, true)));

    // The first active one of three, in either direction.
    const auto prob = make_problem(3, {{1, 2}, {0, 1}, {1, 2}, {2, 1}});
    CHECK(prob.find_edge(1, 2) == 0);
    CHECK(prob.find_edge(2, 1, {false, true, true, true}) == 2);
    CHECK(prob.find_edge(1, 2, {false, true, false, true}) == 3);
    CHECK(prob.find_edge(1, 2, {false, true, false, false}) == -1);
}

TEST_CASE("Edge lookup matches a scan on both sides of the table's node limit", "[edge_index]") {
    constexpr int32_t kLimit = cptp::EdgeIndex::kTableMaxNodes;
    std::mt19937 rng(3);
    for (const int32_t n : {kLimit, kLimit + 1}) {
        check_all_pairs(make_problem(n, random_edges(rng, n, 4 * n, false)));
        check_all_pairs(make_problem(n, random_edges(rng, n, 4 * n, true)));
    }
    check_all_pairs(make_problem(kLimit + 1, {}));
}
