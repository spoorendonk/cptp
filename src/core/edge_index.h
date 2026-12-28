#pragma once

#include "core/static_graph.h"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace cptp {

/// O(1) lookup of the edge between two nodes of a static_graph (#263), built
/// once in O(n^2 + m) for the table, O(m) for the hash. Lookups only read, so
/// threads may share it.
///
/// Up to kTableMaxNodes nodes it is an n x n table: 4 n^2 bytes, at most 4 MB
/// however sparse the graph. Above, it is an open-addressing hash of the edges
/// at most half full: 8 to 16 bytes per edge, no more than the graph itself.
class EdgeIndex {
public:
    static constexpr int32_t kTableMaxNodes = 1024;

    EdgeIndex() = default;

    explicit EdgeIndex(const static_graph& g)
        : table_nodes_(g.num_nodes() <= kTableMaxNodes ? g.num_nodes() : 0) {
        const auto n = static_cast<size_t>(table_nodes_);
        const auto m = static_cast<size_t>(g.num_edges());
        first_.assign(n > 0 ? n * n : std::bit_ceil(2 * m), -1);
        // Downwards, so each pair's chain runs through its edges upwards.
        for (int32_t e = g.num_edges() - 1; e >= 0; --e) {
            const int32_t u = g.edge_source(e);
            const int32_t v = g.edge_target(e);
            const size_t s = slot(g, u, v);
            if (first_[s] >= 0) {
                next_parallel_.resize(m, -1);
                next_parallel_[static_cast<size_t>(e)] = first_[s];
            }
            first_[s] = e;
            if (n > 0) {
                first_[slot(g, v, u)] = e;
            }
        }
    }

    /// The edge of g, the graph this was built from, between u and v, or -1.
    /// Of parallel edges it is the one with the smallest index, the first in
    /// both nodes' incident_edges(). A non-empty edge_active leaves out the
    /// edges it marks false.
    [[nodiscard]] int32_t find(const static_graph& g, int32_t u, int32_t v,
                               const std::vector<bool>& edge_active = {}) const {
        int32_t e = first_[slot(g, u, v)];
        while (e >= 0 && !edge_active.empty() && !edge_active[e]) {
            e = next_parallel_.empty() ? -1 : next_parallel_[e];
        }
        return e;
    }

private:
    /// Where first_ holds the pair's first edge, or -1 if it has none.
    [[nodiscard]] size_t slot(const static_graph& g, int32_t u, int32_t v) const {
        if (table_nodes_ > 0) {
            return (static_cast<size_t>(u) * static_cast<size_t>(table_nodes_)) +
                   static_cast<size_t>(v);
        }
        const auto [a, b] = std::minmax({u, v});
        const uint64_t key =
            ((static_cast<uint64_t>(a) << 32) | static_cast<uint64_t>(b)) * 0x9e3779b97f4a7c15ull;
        const size_t mask = first_.size() - 1;
        size_t s = (key ^ (key >> 32)) & mask;
        while (first_[s] >= 0 && (g.edge_source(first_[s]) != a || g.edge_target(first_[s]) != b)) {
            s = (s + 1) & mask;
        }
        return s;
    }

    int32_t table_nodes_ = 0;             // n for the table, 0 for the hash
    std::vector<int32_t> first_;          // smallest edge of a pair, or -1
    std::vector<int32_t> next_parallel_;  // [e]: next edge of e's pair, or -1; empty if none
};

}  // namespace cptp
