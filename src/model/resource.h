#pragma once

#include <cstdint>
#include <span>
#include <vector>

namespace cptp {

/// A resource constraint on the problem: a capacity row
/// sum_i node_consumption_i y_i <= limit, or an edge resource row
/// sum_e edge_consumption_e x_e + sum_i node_consumption_i y_i <= limit.
struct Resource {
    enum class Type { Capacity, Edge };

    Type type;
    std::vector<double> edge_consumption;  // per-edge resource usage (Edge only)
    std::vector<double> node_consumption;  // per-node resource usage; empty is all 0 (Edge)
    double limit;                          // upper bound
};

}  // namespace cptp
