#include "sep/capacity_rows.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace cptp::sep {

std::vector<EdgeNodeRow> edge_node_rows(const Problem& prob) {
    const auto& graph = prob.graph();
    const int32_t n = prob.num_nodes();
    const int32_t source = prob.source();
    const bool is_tour = prob.is_tour();
    constexpr double kNone = std::numeric_limits<double>::infinity();

    std::vector<EdgeNodeRow> rows;
    for (const auto& row : prob.edge_rows()) {
        if (row.limit <= 0.0 || row.limit >= kNoEdgeRowLimit) {
            continue;
        }
        EdgeNodeRow out;
        out.demand.assign(static_cast<size_t>(n), 0.0);
        bool any = false;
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
            const double w = row.node_amounts[i] + (edges / 2.0);
            out.demand[static_cast<size_t>(i)] = w;
            any = any || w > 0.0;
        }
        if (!any) {
            continue;
        }
        out.capacity = row.limit * (1.0 + 1e-9);
        rows.push_back(std::move(out));
    }
    return rows;
}

}  // namespace cptp::sep
