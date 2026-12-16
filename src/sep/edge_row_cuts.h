#pragma once

#include "sep/separator.h"

#include <cstdint>
#include <optional>
#include <span>
#include <vector>

namespace cptp {
struct EdgeResourceRow;
}  // namespace cptp

namespace cptp::sep {

/// What the cuts of one edge resource row sum_e l_e x_e + sum_i a_i y_i <= L
/// need besides the row: delta(s, v) and delta(t, v), the least l(pi) +
/// a(V(pi)) over the s-v (t-v) paths pi, both ends' amounts counted (#249).
struct EdgeRowCutRow {
    const EdgeResourceRow* row = nullptr;
    std::vector<double> from_source;
    std::vector<double> from_target;  ///< from_source again on a tour
};

/// The rows of `prob` with a limit (L < kNoEdgeRowLimit), each with its
/// distances from the terminals.
std::vector<EdgeRowCutRow> edge_row_cut_rows(const Problem& prob);

// Both cuts take a simple path P = (i_1..i_k) as its nodes and its edges:
// edges[j] joins nodes[j] and nodes[j + 1], so |edges| = k - 1.

/// The cycle cover inequality of an edge row (Kobeaga, Merino and Lozano
/// 2024, eq. 10, after Fischetti, Salazar Gonzalez and Toth 1998) on the
/// cycle through the terminals and P: on a tour, C = 0, P, 0 over head_edge
/// = {0, i_1} and tail_edge = {i_k, 0}, k >= 2; on an s-t path, the path C =
/// s, P, t over head_edge = {s, i_1} and tail_edge = {i_k, t}, k >= 1 (the
/// tour C + {t, s}). Requires l(C) + a(V(C)) > L. The cut is x(C) - y(V(P))
/// <= 0; on a tour where the 2-node tour 0-i_1-0 or 0-i_k-0 fits the row,
/// which that form cuts off, it is x(C) - y(V(P) \ {h}) <= 1 instead, h the
/// node of V(P) allowed there with the largest y_values[h]. nullopt when C
/// fits the row, P is too short or meets a terminal, or no h is allowed.
std::optional<Cut> cycle_cover_cut(const Problem& prob, const EdgeRowCutRow& row,
                                   std::span<const int32_t> nodes, std::span<const int32_t> edges,
                                   int32_t head_edge, int32_t tail_edge,
                                   std::span<const double> y_values, int32_t x_offset,
                                   int32_t y_offset);

/// The path inequality of an edge row (Kobeaga et al. 2024, eqs. 12-13,
/// after Fischetti et al. 1998) on P, k >= 2, no terminal on it:
///   x(P) - y(V(P) \ {i_1, i_k}) - sum_{v in W(P)} x_{i_k v} <= 0,
/// the sum over every edge from i_k to W(P) = {v not in V(P) : bound(v) <=
/// L}, bound(v) = l(P) + a(V(P)) + l_{i_k v} - a_{i_1} + min(delta(v, t) +
/// delta(s, i_1), delta(v, s) + delta(t, i_1)), less a_0 on a tour: the
/// least amount of a route that runs P and leaves i_k for v. nullopt when P
/// is too short or meets a terminal.
std::optional<Cut> path_inequality_cut(const Problem& prob, const EdgeRowCutRow& row,
                                       std::span<const int32_t> nodes,
                                       std::span<const int32_t> edges, int32_t x_offset,
                                       int32_t y_offset);

/// Cycle cover inequalities of the edge rows (#249). From each node off the
/// terminals with y > tol, a path grows along the largest x > tol to nodes
/// off it and off the terminals; per row, each prefix closed through the
/// terminals (both ways on an s-t path) is a candidate, and the most
/// violated cut per start is kept.
class CycleCoverSeparator : public Separator {
public:
    explicit CycleCoverSeparator(const Problem& prob);
    [[nodiscard]] std::string name() const override { return "CycleCover"; }
    std::vector<Cut> separate(const SeparationContext& ctx) override;

private:
    std::vector<EdgeRowCutRow> rows_;
    std::vector<int32_t> to_source_;  ///< an edge {s, v} per node v, or -1
    std::vector<int32_t> to_target_;  ///< an edge {v, t} per node v, or -1
};

/// Path inequalities of the edge rows (#249), from the paths that
/// CycleCoverSeparator grows: per row, each prefix with k >= 2, in both
/// directions, is a candidate, and the most violated cut per start is kept.
class PathInequalitySeparator : public Separator {
public:
    explicit PathInequalitySeparator(const Problem& prob);
    [[nodiscard]] std::string name() const override { return "PathIneq"; }
    std::vector<Cut> separate(const SeparationContext& ctx) override;

private:
    std::vector<EdgeRowCutRow> rows_;
};

}  // namespace cptp::sep
