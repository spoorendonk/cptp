#pragma once

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace cptp {

/// Parse a boolean option value: true/false, 1/0 or on/off, in any case.
/// Throws std::invalid_argument naming the option on anything else, so a
/// typo or an unsupported spelling such as "yes" never reads as false.
inline bool parse_bool_option(std::string_view key, std::string_view value) {
    std::string lower(value);
    std::ranges::transform(lower, lower.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (lower == "true" || lower == "1" || lower == "on") {
        return true;
    }
    if (lower == "false" || lower == "0" || lower == "off") {
        return false;
    }
    throw std::invalid_argument(std::string(key) + " must be true/false, 1/0 or on/off, not '" +
                                std::string(value) + "'");
}

/// Parse a strictly positive int option value: the whole string must be a
/// decimal integer >= 1 that fits in an int. Throws std::invalid_argument
/// naming the option otherwise, so "0", "-5", "10x" or "" never reach code
/// that divides by the value.
inline int parse_positive_int_option(std::string_view key, std::string_view value) {
    int result = 0;
    const char* const first = value.data();
    const char* const end = first + value.size();
    auto [ptr, ec] = std::from_chars(first, end, result);
    if (ec != std::errc{} || ptr != end || result < 1) {
        throw std::invalid_argument(std::string(key) + " must be a positive integer, not '" +
                                    std::string(value) + "'");
    }
    return result;
}

/// Parse a root cut-loop limit (root_sepa_rounds, root_sepa_stall): "highs"
/// keeps HiGHS's own and is -1, "unlimited" lifts it and is 0, and a positive
/// integer N replaces it and is N (HighsUserHooks's encoding). Throws
/// std::invalid_argument naming the option on anything else.
inline int parse_root_limit_option(std::string_view key, std::string_view value) {
    if (value == "highs") {
        return -1;
    }
    if (value == "unlimited") {
        return 0;
    }
    try {
        return parse_positive_int_option(key, value);
    } catch (const std::invalid_argument&) {
        throw std::invalid_argument(std::string(key) +
                                    " must be highs, unlimited or a positive integer, not '" +
                                    std::string(value) + "'");
    }
}

/// The option value parse_root_limit_option reads as `limit`.
inline std::string root_limit_name(int limit) {
    if (limit < 0) {
        return "highs";
    }
    if (limit == 0) {
        return "unlimited";
    }
    return std::to_string(limit);
}

/// The on/off switches of the cut families, each at its default.
struct CutFamilyFlags {
    bool enable_sec = true;
    bool enable_rci = true;
    bool enable_multistar = true;
    bool enable_comb = false;
    bool enable_rglm = false;
    bool enable_spi = false;
    // Cycle cover of the edge resource rows (#249). Off until measured.
    bool enable_cycle_cover = false;
    // Path inequalities of the edge resource rows (#249). Off since #261's
    // full solves (survey and drone, one thread, 30 s): the same instances
    // solved, no solve time gain beyond the noise, and a small steady cost
    // where they cut little (drone E10). At the root (#249) they close some
    // gap, but under HiGHS's default root limits they end the cut loop early
    // and weaken a few roots.
    bool enable_path_ineq = false;
    // RCI and RGLM also separate on the surrogate row of all bounded rows
    // (#112), next to the capacity rows. Off until measured (#113).
    bool capacity_cut_surrogate = false;
    // RCI, multistar and RGLM also separate on a node row derived from each
    // edge resource row (#250), next to the capacity rows. Off since #250's
    // root measurement: no gain on survey, a small root gain on drone at
    // E2.5/E5 with n <= 100, mostly from multistar, and RCI and RGLM
    // separation time up to about 5.5x. #261's full drone solves keep it off:
    // the same instances solved and no solve time gain beyond the noise, also
    // at E2.5/E5 where the roots gained, and no measurable solve time cost at
    // E10. It may still pay where an edge row binds more tightly than there.
    bool capacity_cut_edge_rows = false;
    // Multistar also separates on each target's largest depot-target min-cut
    // side, not only the Gomory-Hu tree's smallest (#168). On since #167's
    // measurement: solves took about 6% less time.
    bool multistar_largest_side = true;
    // With multistar_largest_side, that side also keeps the support components
    // cut off from both the depot and the target (#238). It gave better root
    // bounds and fewer nodes on most of 15 small instances, with denser cuts.
    // Not timed yet, so off.
    bool multistar_side_components = false;

    /// Parse `value` into the switch `key` names and return true, or return
    /// false when `key` names none. Throws as parse_bool_option does.
    bool parse(std::string_view key, std::string_view value) {
        const auto all = flags();
        const auto* it =
            std::ranges::find_if(all, [key](const auto& entry) { return entry.first == key; });
        if (it == all.end()) {
            return false;
        }
        this->*(it->second) = parse_bool_option(key, value);
        return true;
    }

    /// Append each switch that is not at its default as "key=on" or "key=off".
    void append_nondefault(std::vector<std::string>& settings) const {
        const CutFamilyFlags defaults;
        for (const auto& [name, flag] : flags()) {
            if (this->*flag != defaults.*flag) {
                settings.push_back(std::string(name) + (this->*flag ? "=on" : "=off"));
            }
        }
    }

private:
    using Flag = bool CutFamilyFlags::*;
    using Entry = std::pair<std::string_view, Flag>;
    static std::array<Entry, 12> flags() {
        return std::to_array<Entry>({
            {"enable_sec", &CutFamilyFlags::enable_sec},
            {"enable_rci", &CutFamilyFlags::enable_rci},
            {"enable_multistar", &CutFamilyFlags::enable_multistar},
            {"enable_comb", &CutFamilyFlags::enable_comb},
            {"enable_rglm", &CutFamilyFlags::enable_rglm},
            {"enable_spi", &CutFamilyFlags::enable_spi},
            {"enable_cycle_cover", &CutFamilyFlags::enable_cycle_cover},
            {"enable_path_ineq", &CutFamilyFlags::enable_path_ineq},
            {"capacity_cut_surrogate", &CutFamilyFlags::capacity_cut_surrogate},
            {"capacity_cut_edge_rows", &CutFamilyFlags::capacity_cut_edge_rows},
            {"multistar_largest_side", &CutFamilyFlags::multistar_largest_side},
            {"multistar_side_components", &CutFamilyFlags::multistar_side_components},
        });
    }
};

/// The limits of HiGHS's root cut loop on the main MIP (#150), each in
/// parse_root_limit_option's encoding: -1 keeps HiGHS's own (a cap of
/// 2*sqrt(log2 tree size) rounds, a stall limit of 3), 0 lifts it, N > 0
/// replaces it.
struct RootSeparationLimits {
    int rounds = -1;  // root_sepa_rounds: the round cap
    int stall = -1;   // root_sepa_stall: stalled rounds before the loop stops

    /// Parse `value` into the limit `key` names and return true, or return
    /// false when `key` is neither option.
    bool parse(std::string_view key, std::string_view value) {
        if (key == "root_sepa_rounds") {
            rounds = parse_root_limit_option(key, value);
            return true;
        }
        if (key == "root_sepa_stall") {
            stall = parse_root_limit_option(key, value);
            return true;
        }
        return false;
    }

    /// Append each limit that is not HiGHS's as "key=value".
    void append_nondefault(std::vector<std::string>& settings) const {
        if (rounds != -1) {
            settings.push_back("root_sepa_rounds=" + root_limit_name(rounds));
        }
        if (stall != -1) {
            settings.push_back("root_sepa_stall=" + root_limit_name(stall));
        }
    }
};

}  // namespace cptp
