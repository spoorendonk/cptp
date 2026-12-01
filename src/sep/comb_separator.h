#pragma once

#include "sep/separator.h"

namespace cptp::sep {

/// Comb (blossom) inequality separator: x(E(H)) + sum_j x(e_j) - y(H) <= (t-1)/2
/// for a handle H and t >= 3 odd node-disjoint edge teeth e_j. Handles come from
/// the extended Padberg-Hong odd-component heuristic of Kobeaga, Merino and
/// Lozano (2024); see comb_separator.cpp. In s-t mode the terminals are merged.
class CombSeparator : public Separator {
public:
    [[nodiscard]] std::string name() const override { return "Comb"; }
    std::vector<Cut> separate(const SeparationContext& ctx) override;
};

}  // namespace cptp::sep
