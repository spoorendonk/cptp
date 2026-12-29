#include "sep/capacity_rows.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace cptp::sep {

std::vector<double> edge_node_weights(const Problem& prob, const EdgeResourceRow& row) {
    const auto& graph = prob.graph();
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const bool is_tour = prob.is_tour();
    constexpr double kNone = std::numeric_limits<double>::infinity();

    std::vector<double> weights(static_cast<size_t>(n), 0.0);
    for (int32_t i = 0; i < n; ++i) {
        double m1 = kNone;     // least amount at i
        double m2 = kNone;     // second least
        double twice = kNone;  // twice the least depot edge's amount at i
        for (auto e : graph.incident_edges(i)) {
            const double l = row.edge_amounts[e];
            if (l < m1) {
                m2 = m1;
                m1 = l;
            } else if (l < m2) {
                m2 = l;
            }
            if (is_tour && (i == source || graph.other_endpoint(e, i) == source)) {
                twice = std::min(twice, 2.0 * l);
            }
        }
        const bool one_edge = !is_tour && (i == source || i == prob.target());
        double edges = one_edge ? m1 : std::min(m1 + m2, twice);
        if (!std::isfinite(edges)) {
            edges = 0.0;  // no route visits i
        }
        weights[static_cast<size_t>(i)] = row.node_amounts[i] + (edges / 2.0);
    }
    return weights;
}

std::vector<EdgeNodeRow> edge_node_rows(const Problem& prob) {
    std::vector<EdgeNodeRow> rows;
    for (const auto& row : prob.edge_rows()) {
        if (row.limit <= 0.0 || row.limit >= kNoEdgeRowLimit) {
            continue;
        }
        EdgeNodeRow out;
        out.demand = edge_node_weights(prob, row);
        if (std::ranges::none_of(out.demand, [](double w) { return w > 0.0; })) {
            continue;
        }
        out.capacity = row.limit * (1.0 + 1e-9);
        rows.push_back(std::move(out));
    }
    return rows;
}

}  // namespace cptp::sep
