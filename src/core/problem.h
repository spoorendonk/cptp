#pragma once

#include "core/edge_index.h"
#include "core/static_graph.h"

#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace cptp {

using Graph = static_graph;

struct Edge {
    int32_t tail;
    int32_t head;
};

/// Adjacency list entry: an edge index and the neighbor reachable via it.
struct AdjEntry {
    int32_t edge;
    int32_t neighbor;
};

/// The limit at or above which an edge resource row is no limit and is left
/// out of the model, as sep::kInfiniteCapacity is for a capacity row.
constexpr double kNoEdgeRowLimit = 1e17;

/// Edge resource row sum_e l_e x_e + sum_i a_i y_i <= L: amounts counted along
/// the tour's edges and at its nodes (battery, time, exposure), separate from
/// the travel cost. A tour's depot edge used twice (x_e = 2) counts twice.
struct EdgeResourceRow {
    std::vector<double> edge_amounts;  ///< l_e, one per edge, >= 0
    std::vector<double> node_amounts;  ///< a_i, one per node, >= 0; empty in build means all 0
    double limit = 0.0;                ///< L >= 0; L >= kNoEdgeRowLimit is no limit
};

/// CPTP instance: undirected graph with profits, costs, m >= 1 capacity rows
/// sum_i d^k_i y_i <= Q_k (k = 0..m-1) and R >= 0 edge resource rows
/// (EdgeResourceRow), all of which a solution must satisfy. The single-row
/// accessors (demand(v), demands(), capacity()) are capacity row 0.
class Problem {
public:
    Problem() = default;

    /// Build from raw data (copies from spans), one capacity row.
    /// edges[i] = {tail, head} with tail < head.
    void build(int32_t num_nodes, std::span<const Edge> edges, std::span<const double> edge_costs,
               std::span<const double> profits, std::span<const double> demands, double capacity,
               int32_t source = 0, int32_t target = 0);

    /// Build by moving owned vectors (avoids copies when caller no longer needs
    /// them), one capacity row.
    void build(int32_t num_nodes, std::span<const Edge> edges, std::vector<double> edge_costs,
               std::vector<double> profits, std::vector<double> demands, double capacity,
               int32_t source = 0, int32_t target = 0);

    /// Build with m = demand_rows.size() >= 1 capacity rows: demand_rows[k] has
    /// one entry per node and capacities[k] is its limit. edge_rows are the R
    /// edge resource rows, none by default.
    void build(int32_t num_nodes, std::span<const Edge> edges, std::vector<double> edge_costs,
               std::vector<double> profits, std::vector<std::vector<double>> demand_rows,
               std::vector<double> capacities, int32_t source = 0, int32_t target = 0,
               std::vector<EdgeResourceRow> edge_rows = {});

    // --- Accessors ---
    [[nodiscard]] const Graph& graph() const { return graph_; }
    /// The edge between u and v, or -1 if there is none, in O(1) (EdgeIndex).
    /// When edge_active is non-empty, inactive edges are left out.
    [[nodiscard]] int32_t find_edge(int32_t u, int32_t v,
                                    const std::vector<bool>& edge_active = {}) const {
        return edge_index_.find(graph_, u, v, edge_active);
    }
    [[nodiscard]] int32_t num_nodes() const { return num_nodes_; }
    [[nodiscard]] int32_t num_edges() const { return num_edges_; }
    [[nodiscard]] int32_t source() const { return source_; }
    [[nodiscard]] int32_t target() const { return target_; }
    [[nodiscard]] int32_t depot() const { return source_; }  // backward compat alias
    [[nodiscard]] bool is_tour() const { return source_ == target_; }
    /// Number of capacity rows m (>= 1 once built).
    [[nodiscard]] int32_t num_capacities() const {
        return static_cast<int32_t>(capacities_.size());
    }
    [[nodiscard]] double capacity() const { return capacities_[0]; }
    [[nodiscard]] double capacity(int32_t k) const { return capacities_[k]; }
    [[nodiscard]] const std::vector<double>& capacities() const { return capacities_; }

    [[nodiscard]] double edge_cost(int32_t e) const { return edge_costs_[e]; }
    [[nodiscard]] double profit(int32_t v) const { return profits_[v]; }
    [[nodiscard]] double demand(int32_t v) const { return demands_[0][v]; }
    [[nodiscard]] double demand(int32_t k, int32_t v) const { return demands_[k][v]; }

    [[nodiscard]] const std::vector<double>& edge_costs() const { return edge_costs_; }
    [[nodiscard]] const std::vector<double>& profits() const { return profits_; }
    [[nodiscard]] const std::vector<double>& demands() const { return demands_[0]; }
    [[nodiscard]] const std::vector<double>& demands(int32_t k) const { return demands_[k]; }
    [[nodiscard]] const std::vector<std::vector<double>>& demand_rows() const { return demands_; }

    /// Number of edge resource rows R (0 unless build was given some).
    [[nodiscard]] int32_t num_edge_rows() const { return static_cast<int32_t>(edge_rows_.size()); }
    /// Edge resource row r, its node_amounts filled (zeros when build had none).
    [[nodiscard]] const EdgeResourceRow& edge_row(int32_t r) const { return edge_rows_[r]; }
    [[nodiscard]] const std::vector<EdgeResourceRow>& edge_rows() const { return edge_rows_; }

    /// True when node v fits alone under every capacity row: d^k_v <= Q_k for all k.
    [[nodiscard]] bool fits_alone(int32_t v) const;

    /// True when x (one value per edge) and y (one per node) satisfy every
    /// limited edge resource row within tol: sum_e l_e x_e + sum_i a_i y_i <=
    /// L + tol. Always true for R = 0.
    [[nodiscard]] bool satisfies_edge_rows(std::span<const double> x, std::span<const double> y,
                                           double tol = 1e-6) const;

    std::string name;

private:
    Graph graph_;
    EdgeIndex edge_index_;  // of graph_
    int32_t num_nodes_ = 0;
    int32_t num_edges_ = 0;
    int32_t source_ = 0;
    int32_t target_ = 0;
    std::vector<double> capacities_ = {0.0};
    std::vector<double> edge_costs_;
    std::vector<double> profits_;
    std::vector<std::vector<double>> demands_ = {{}};
    std::vector<EdgeResourceRow> edge_rows_;
};

}  // namespace cptp
