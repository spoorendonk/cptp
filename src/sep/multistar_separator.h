#pragma once

#include "sep/separator.h"

namespace cptp::sep {

/// Multistar inequality separator.
/// Strengthens capacity cuts using knapsack-like reasoning.
/// With m capacity rows, cuts come from each bounded row's d^k and Q_k as
/// `rows` selects, Q_k less the terminals' demand and the terminals weighted
/// 0 (residual_capacity, #170).
///
/// Each target node's set S is the smallest depot-target min-cut side the
/// Gomory-Hu tree gives. With `largest_side` it also tries the largest one
/// (#168): one depot-to-target max-flow on the support graph per target, S
/// being the nodes the residual does not reach from the depot that are
/// connected to the target within that set (so unvisited customers and
/// components cut off from both ends stay out). Residuals up to
/// kSideResidualTol count as none, so S may be a cut slightly above the
/// minimum; the GLM is valid on any S without the depot, and its violation is
/// computed from S. Each S is cut once. It needs the context's support graph
/// and is skipped without it. With `all_components` that largest S also keeps
/// the components cut off from both ends, but not the nodes without support
/// edges (#238).
///
/// With `edge_rows`, also the node row of each edge resource row
/// (edge_node_rows, #250), after the capacity rows and as they are.
class MultistarSeparator : public Separator {
public:
    explicit MultistarSeparator(CapacityRows rows = CapacityRows::kAll, bool largest_side = false,
                                bool edge_rows = false, bool all_components = false)
        : rows_(rows),
          largest_side_(largest_side),
          edge_rows_(edge_rows),
          all_components_(all_components) {}
    [[nodiscard]] std::string name() const override { return "Multistar"; }
    std::vector<Cut> separate(const SeparationContext& ctx) override;

private:
    CapacityRows rows_;
    bool largest_side_;
    bool edge_rows_;
    bool all_components_;
};

}  // namespace cptp::sep
