#include "model/model.h"

#include "model/highs_bridge.h"
#include "model/hyperplane.h"
#include "model/options.h"
#include "parallel/parallel.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <map>
#include <memory>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <thread>

#ifdef __linux__
#include <unistd.h>
#endif

#include "heuristic/primal_heuristic.h"
#include "mip/HighsUserSeparator.h"
#include "preprocess/edge_elimination.h"
#include "preprocess/ng_labeling.h"
#include "sep/comb_separator.h"
#include "sep/edge_row_cuts.h"
#include "sep/multistar_separator.h"
#include "sep/rci_separator.h"
#include "sep/rglm_separator.h"
#include "sep/sec_separator.h"
#include "sep/spi_separator.h"
#include "util/timer.h"

namespace cptp {

namespace {

int32_t count_finite_bounds(std::span<const double> bounds) {
    return static_cast<int32_t>(
        std::count_if(bounds.begin(), bounds.end(), [](double v) { return std::isfinite(v); }));
}

bool has_feasible_heuristic(const heuristic::HeuristicResult& r) {
    return !r.col_values.empty() && std::isfinite(r.objective) &&
           r.objective < std::numeric_limits<double>::max() / 2.0;
}

unsigned detect_physical_cores() {
#ifdef __linux__
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    if (n > 0) {
        return static_cast<unsigned>(n);
    }
#endif
    unsigned logical = std::thread::hardware_concurrency();
    return (logical > 0) ? logical : 1u;
}

std::string join_tokens(const std::vector<std::string>& tokens, std::string_view delim = " ") {
    if (tokens.empty()) {
        return {};
    }
    std::ostringstream oss;
    for (size_t i = 0; i < tokens.size(); ++i) {
        if (i) {
            oss << delim;
        }
        oss << tokens[i];
    }
    return oss.str();
}

constexpr int32_t kWarmStartLsStartsPerThread = 4;

/// Sets an unknown `branch_hyper` mode to "off", with a warning.
void normalize_branch_hyper(Logger& logger, std::string& branch_hyper) {
    static constexpr std::string_view kValidModes[] = {"off",    "pairs",       "clusters",
                                                       "demand", "cardinality", "all"};
    if (std::ranges::find(kValidModes, branch_hyper) == std::end(kValidModes)) {
        logger.log("Warning: unknown branch_hyper mode '{}', using 'off'", branch_hyper);
        branch_hyper = "off";
    }
}

RCFixingStrategy parse_rc_fixing(const std::string& value) {
    if (value == "off") {
        return RCFixingStrategy::off;
    }
    if (value == "root_only") {
        return RCFixingStrategy::root_only;
    }
    if (value == "on_ub_improvement") {
        return RCFixingStrategy::on_ub_improvement;
    }
    if (value == "periodic") {
        return RCFixingStrategy::periodic;
    }
    if (value == "adaptive") {
        return RCFixingStrategy::adaptive;
    }
    throw std::invalid_argument(
        "rc_fixing must be off, root_only, on_ub_improvement, periodic or adaptive, not " + value);
}

/// The walk labeling's bounds from every node, row by row, or none when one of
/// the labelings gives none. Only after a root walk labeling that ended.
std::vector<double> all_pairs_lower_bounds(const Problem& prob, Logger& logger,
                                           preprocess::LabelRows label_rows, int64_t max_queue_pops,
                                           preprocess::LabelingDeadline deadline, bool two_cycle,
                                           int32_t thread_limit) {
    logger.log("Lower bounds all pairs calculation:");
    const Timer timer;
    const int32_t n = prob.num_nodes();
    std::vector<double> all_pairs(static_cast<size_t>(n) * static_cast<size_t>(n),
                                  std::numeric_limits<double>::infinity());
    // An empty row (row 0 has a zero-demand negative cycle) would
    // leave infinity, "unreachable", for its source: drop all pairs.
    // Row 0 runs unbounded, as the root labeling showed it ends; rows
    // k >= 1 keep the root's budget, since the root run skips
    // a row that exhausts it and so proves nothing about it. Each
    // labeling stops at the root labelings' share of the limit
    // (#143, #258), giving an empty row.
    std::atomic<bool> any_empty = false;
    parallel::parallel_for(
        0, n,
        [&](int s) {
            if (any_empty) {
                return;  // all pairs is dropped anyway
            }
            auto row = preprocess::labeling_from(prob, s, 0, label_rows, max_queue_pops, nullptr,
                                                 deadline, two_cycle);
            if (row.empty()) {
                any_empty = true;
                return;
            }
            std::ranges::copy(row, all_pairs.begin() + static_cast<ptrdiff_t>(s) * n);
        },
        thread_limit);
    if (any_empty) {
        logger.log("  no bounds produced");
        return {};
    }
    logger.log("  all_pairs_reachable={}/{}  time={:.3f}s", count_finite_bounds(all_pairs),
               static_cast<int64_t>(n) * static_cast<int64_t>(n), timer.elapsed_seconds());
    return all_pairs;
}

}  // namespace

Model::Model() = default;

void Model::set_problem(Problem prob) {
    problem_ = std::move(prob);
    built_ = true;
}

void Model::set_graph(int32_t num_nodes, std::span<const Edge> edges,
                      std::span<const double> edge_costs) {
    num_nodes_ = num_nodes;
    edges_.assign(edges.begin(), edges.end());
    edge_costs_.assign(edge_costs.begin(), edge_costs.end());
    built_ = false;
}

void Model::set_source(int32_t source) {
    source_ = source;
    built_ = false;
}

void Model::set_target(int32_t target) {
    target_ = target;
    built_ = false;
}

void Model::set_depot(int32_t depot) {
    source_ = depot;
    target_ = depot;
    built_ = false;
}

void Model::set_profits(std::span<const double> profits) {
    profits_.assign(profits.begin(), profits.end());
    built_ = false;
}

void Model::add_capacity_resource(std::span<const double> demands, double limit) {
    Resource res;
    res.type = Resource::Type::Capacity;
    res.node_consumption.assign(demands.begin(), demands.end());
    res.limit = limit;
    resources_.push_back(std::move(res));
    built_ = false;
}

void Model::add_edge_resource(std::span<const double> edge_amounts, double limit,
                              std::span<const double> node_amounts) {
    Resource res;
    res.type = Resource::Type::Edge;
    res.edge_consumption.assign(edge_amounts.begin(), edge_amounts.end());
    res.node_consumption.assign(node_amounts.begin(), node_amounts.end());
    res.limit = limit;
    resources_.push_back(std::move(res));
    built_ = false;
}

void Model::build_problem() {
    if (built_) {
        return;
    }

    // One capacity row per capacity resource, in the order added; with none,
    // a single unbounded row.
    // Edge resource rows likewise, in the order added.
    std::vector<std::vector<double>> demand_rows;
    std::vector<double> capacities;
    std::vector<EdgeResourceRow> edge_rows;
    for (const auto& res : resources_) {
        switch (res.type) {
            case Resource::Type::Capacity:
                demand_rows.push_back(res.node_consumption);
                capacities.push_back(res.limit);
                break;
            case Resource::Type::Edge:
                edge_rows.push_back({res.edge_consumption, res.node_consumption, res.limit});
                break;
        }
    }
    if (demand_rows.empty()) {
        demand_rows.emplace_back(num_nodes_, 0.0);
        capacities.push_back(1e18);
    }

    // Copy the inputs: build may throw, and the Model must keep them for the
    // next build (after a failed one, or after a later setter call).
    std::vector<double> profits = profits_;
    if (profits.empty()) {
        profits.assign(num_nodes_, 0.0);
    }

    problem_.build(num_nodes_, edges_, edge_costs_, std::move(profits), std::move(demand_rows),
                   std::move(capacities), source_, target_, std::move(edge_rows));
    built_ = true;
}

SolveResult Model::solve(const SolverOptions& options) {
    build_problem();

    Timer timer;
    const auto solve_start = std::chrono::steady_clock::now();

    int32_t random_seed = 0;
    bool output_flag = true;
    for (const auto& [key, value] : options) {
        if (key == "output_flag") {
            output_flag = parse_bool_option(key, value);
        }
    }
    logger_.set_enabled(output_flag);
    logger_.log("cptp-solve {}", CPTP_VERSION);

    Highs highs;
    // Our defaults (user options can override)
    highs.setOptionValue("presolve", "off");

    // Intercept our custom options, forward the rest to HiGHS
    // --- Bounds & Preprocessing ---
    bool labeling_elim_bounds = true;
    bool all_pairs_bounds = false;
    bool edge_elimination = true;
    bool edge_elimination_nodes = true;
    bool bounds_propagation = true;

    // --- Separation (global) ---
    int32_t separation_interval = 1;
    double separation_tol = sep::kDefaultFracTol;
    int32_t max_cuts_per_round = 10;
    // HiGHS's root cut loop on the main MIP (#150): HiGHS's limits by default.
    RootSeparationLimits root_limits;

    // --- Heuristics: warm-start ---
    bool heu_ws = true;
    int32_t heu_ws_ls_max_iter = 1000;

    // --- Heuristics: LP-guided ---
    bool heu_lpg = true;
    int heu_lpg_strategy = 0;
    double heu_lpg_budget_ms = 0.0;  // per callback; 0 = no limit (#217)
    int64_t heu_lpg_node_interval = 200;
    int32_t heu_lpg_deterministic_restarts = 32;
    double heu_lpg_edge_threshold = 0.1;
    double heu_lpg_node_threshold = 0.5;
    double heu_lpg_lp_threshold = 0.1;
    double heu_lpg_seed_threshold = 0.3;

    // --- Heuristics: HiGHS sub-MIP ---
    bool heu_highs_submip_sec = true;

    // --- SPI separator ---
    int32_t spi_max_dp_size = 15;
    int32_t spi_max_seeds = 50;
    int32_t spi_max_grow_candidates = 40;

    // --- RC fixing ---
    // rc_fixing_labeling is walk by measurement (#252: 108 solves with each,
    // ng-paths at the root): both solved 86, ng about 5% slower in the mean.
    RCFixingSettings rc_settings;

    // --- Labeling work limit ---
    int64_t labeling_max_queue_pops = 1'000'000;
    // Capacity rows the labeling bounds come from (#101). `first` by
    // measurement (#104: 10 binding multicap instances x m = 2, 5, 10, median
    // ratios vs first): `all` gains mainly at m = 10 (more fixings on 5/10, at
    // 1.18x total time), `surrogate` costs ~1.5x labeling time and ~1.0x total
    // with more fixings on one instance only, and `vector` costs 3x at m = 10
    // with labelings of up to 972 s (#115).
    std::string labeling_rows = "first";
    // How edge elimination joins the labeling's two halves (#144): `min`
    // takes each half at its cheapest label, `load` joins row 0's fronts so
    // the halves together fit Q_0. labeling_2cycle forbids u -> v -> u in the
    // single-row labelings. By measurement (#144: 10 binding multicap
    // instances, m = 2, Mac mini): `load` eliminates edges at the warm-start
    // UB on 6/10 (up to 1273/1770) at 0.98-1.37x labeling time (median ~1.1x,
    // at most +4 ms); 2-cycle elimination eliminates more still, but its
    // labeling takes up to 73x as long (13 s on B-n57-k7-20), so it is off.
    bool join_by_load = true;
    bool labeling_2cycle = false;
    // The labeling behind the root's bounds (#251): `walk` (labeling_from) or
    // `ng`, which runs ng_root_bounds (ng-paths) after it and takes the bounds
    // of that where it has any. `ng` by measurement (#251: 60 instances
    // without edge rows, one seed, one thread, 30 s, ng-paths alone): it
    // solved 49 against 47, in about half the time.
    bool root_ng = true;
    // The rows the ng-paths carry: the tightest edge row, else capacity row 0.
    // By measurement (#253: 12 survey instances, 50 to 200 nodes, one seed,
    // 50 s): `edge` solved the most, 9, and took about half the time of `first`
    // where all choices solved; `both` ran into half the time limit on 6.
    auto root_rows = preprocess::kDefaultRootRows;

    // --- Cut families ---
    CutFamilyFlags cut_flags;
    int32_t max_cuts_sec = -1;
    int32_t max_cuts_rci = -1;
    int32_t max_cuts_multistar = -1;
    int32_t max_cuts_comb = -1;
    int32_t max_cuts_rglm = -1;
    int32_t max_cuts_spi = -1;
    // Capacity rows the capacity cut families build cuts from (#91). `all` by
    // measurement (#99, on #86): row 0 alone left ~8% more root gap and ~1.3x
    // the nodes on the m = 2, 5, 10 smoke set; most_violated tied at the median
    // with a worse upper quartile in nodes and time.
    std::string capacity_cut_rows = "all";

    // --- Other ---
    std::string branch_hyper = "off";
    double cutoff = std::numeric_limits<double>::infinity();
    int32_t preproc_fast_restarts = 12;

    double user_time_limit = -1.0;  // -1 = no limit specified

    std::map<std::string, std::string> accepted_highs_options;
    bool threads_option_explicit = false;

    for (const auto& [key, value] : options) {
        auto parse_bool = [&key](const std::string& v) { return parse_bool_option(key, v); };
        if (key == "presolve") {
            if (value != "off" && value != "false" && value != "0") {
                logger_.log(
                    "Warning: option presolve={} requested, but cptp-bac currently "
                    "forces presolve=off",
                    value);
            }
            continue;
        }
        // --- Bounds & Preprocessing ---
        if (key == "labeling_elim_bounds") {
            labeling_elim_bounds = parse_bool(value);
            continue;
        }
        if (key == "all_pairs_bounds") {
            all_pairs_bounds = parse_bool(value);
            continue;
        }
        if (key == "edge_elimination") {
            edge_elimination = parse_bool(value);
            continue;
        }
        if (key == "edge_elimination_nodes") {
            edge_elimination_nodes = parse_bool(value);
            continue;
        }
        if (key == "bounds_propagation") {
            bounds_propagation = parse_bool(value);
            continue;
        }
        // --- Separation ---
        if (key == "separation_interval") {
            separation_interval = std::stoi(value);
            continue;
        }
        if (key == "separation_tol") {
            separation_tol = std::stod(value);
            continue;
        }
        if (key == "max_cuts_per_round") {
            max_cuts_per_round = std::stoi(value);
            continue;
        }
        if (root_limits.parse(key, value)) {
            continue;
        }
        // --- Heuristics: warm-start ---
        if (key == "heu_ws") {
            heu_ws = parse_bool(value);
            continue;
        }
        if (key == "heu_ws_ls_max_iter") {
            heu_ws_ls_max_iter = std::stoi(value);
            continue;
        }
        // --- Heuristics: LP-guided ---
        if (key == "heu_lpg") {
            heu_lpg = parse_bool(value);
            continue;
        }
        if (key == "heu_lpg_strategy") {
            heu_lpg_strategy = std::stoi(value);
            continue;
        }
        if (key == "heu_lpg_budget_ms") {
            heu_lpg_budget_ms = std::stod(value);
            continue;
        }
        if (key == "heu_lpg_node_interval") {
            heu_lpg_node_interval = std::stoll(value);
            continue;
        }
        if (key == "heu_lpg_deterministic_restarts") {
            heu_lpg_deterministic_restarts = std::stoi(value);
            continue;
        }
        if (key == "heu_lpg_edge_threshold") {
            heu_lpg_edge_threshold = std::stod(value);
            continue;
        }
        if (key == "heu_lpg_node_threshold") {
            heu_lpg_node_threshold = std::stod(value);
            continue;
        }
        if (key == "heu_lpg_lp_threshold") {
            heu_lpg_lp_threshold = std::stod(value);
            continue;
        }
        if (key == "heu_lpg_seed_threshold") {
            heu_lpg_seed_threshold = std::stod(value);
            continue;
        }
        // --- Heuristics: HiGHS sub-MIP ---
        if (key == "heu_highs_submip_sec") {
            heu_highs_submip_sec = parse_bool(value);
            continue;
        }
        // --- SPI separator ---
        if (key == "spi_max_dp_size") {
            spi_max_dp_size = std::stoi(value);
            continue;
        }
        if (key == "spi_max_seeds") {
            spi_max_seeds = std::stoi(value);
            continue;
        }
        if (key == "spi_max_grow_candidates") {
            spi_max_grow_candidates = std::stoi(value);
            continue;
        }
        // --- RC fixing ---
        if (key == "rc_fixing") {
            rc_settings.strategy = parse_rc_fixing(value);
            continue;
        }
        if (key == "rc_fixing_interval") {
            rc_settings.periodic_interval = parse_positive_int_option(key, value);
            continue;
        }
        if (key == "rc_fixing_to_one") {
            rc_settings.fix_to_one = parse_bool(value);
            continue;
        }
        if (key == "rc_fixing_labeling") {
            rc_settings.ng = preprocess::parse_ng_option(key, value);
            continue;
        }
        if (key == "labeling_max_queue_pops") {
            labeling_max_queue_pops = std::stoll(value);
            continue;
        }
        if (key == "labeling_rows") {
            preprocess::parse_label_rows(value);  // reject an unknown value here
            labeling_rows = value;
            continue;
        }
        if (key == "labeling_join") {
            join_by_load = preprocess::parse_join_by_load(value);
            continue;
        }
        if (key == "labeling_2cycle") {
            labeling_2cycle = parse_bool(value);
            continue;
        }
        if (key == "labeling_root") {
            root_ng = preprocess::parse_ng_option(key, value);
            continue;
        }
        if (key == "labeling_root_rows") {
            root_rows = preprocess::parse_ng_rows(value);
            continue;
        }
        // --- Cut families ---
        if (cut_flags.parse(key, value)) {
            continue;
        }
        if (key == "capacity_cut_rows") {
            sep::parse_capacity_rows(value);  // reject an unknown value here
            capacity_cut_rows = value;
            continue;
        }
        if (key == "max_cuts_sec") {
            max_cuts_sec = std::stoi(value);
            continue;
        }
        if (key == "max_cuts_rci") {
            max_cuts_rci = std::stoi(value);
            continue;
        }
        if (key == "max_cuts_multistar") {
            max_cuts_multistar = std::stoi(value);
            continue;
        }
        if (key == "max_cuts_comb") {
            max_cuts_comb = std::stoi(value);
            continue;
        }
        if (key == "max_cuts_rglm") {
            max_cuts_rglm = std::stoi(value);
            continue;
        }
        if (key == "max_cuts_spi") {
            max_cuts_spi = std::stoi(value);
            continue;
        }
        // --- Other ---
        if (key == "cutoff") {
            cutoff = std::stod(value);
            // NaN would accept no tour at all (#196).
            if (std::isnan(cutoff)) {
                throw std::invalid_argument("cutoff must be a number, not " + value);
            }
            continue;
        }
        if (key == "branch_hyper") {
            branch_hyper = value;
            continue;
        }
        if (key == "preproc_fast_restarts") {
            preproc_fast_restarts = std::stoi(value);
            continue;
        }
        if (key == "output_flag") {
            output_flag = parse_bool(value);
            continue;
        }
        if (key == "random_seed") {
            random_seed = std::stoi(value);
            // Forward to HiGHS but don't duplicate in accepted_highs_options
            // (we log it ourselves in nondefault_settings).
            highs.setOptionValue(key, value);
            continue;
        }
        if (key == "time_limit") {
            user_time_limit = std::stod(value);
            // Don't set on HiGHS yet; we adjust for preprocessing time later.
            accepted_highs_options[key] = value;
            continue;
        }
        auto status = highs.setOptionValue(key, value);
        if (status != HighsStatus::kOk) {
            logger_.log("Warning: HiGHS rejected option {} = {}", key, value);
        } else {
            accepted_highs_options[key] = value;
            if (key == "threads") {
                threads_option_explicit = true;
            }
        }
    }

    // HiGHS's own `parallel` default ("choose") stands: its parallel tree
    // search is on unless the user sets parallel=off. The callbacks are safe
    // under it (#152, #153) and it was faster on the #154 smoke set.

    // Before the settings line is built, so it reports the mode that runs.
    normalize_branch_hyper(logger_, branch_hyper);

    // Cascading disables: labeling_elim_bounds=false disables bounds-dependent
    // features
    if (!labeling_elim_bounds) {
        edge_elimination = false;
        edge_elimination_nodes = false;
        bounds_propagation = false;
        all_pairs_bounds = false;
        logger_.log(
            "labeling_elim_bounds=false: cascading off edge_elimination, "
            "edge_elimination_nodes, bounds_propagation, all_pairs_bounds");
    }

    preproc_fast_restarts = std::max<int32_t>(1, preproc_fast_restarts);
    heu_lpg_node_interval = std::max<int64_t>(1, heu_lpg_node_interval);
    heu_lpg_deterministic_restarts = std::max<int32_t>(1, heu_lpg_deterministic_restarts);
    heu_ws_ls_max_iter = std::max<int32_t>(1, heu_ws_ls_max_iter);
    HighsInt highs_threads_option = 0;
    if (highs.getOptionValue("threads", highs_threads_option) != HighsStatus::kOk) {
        highs_threads_option = 0;
    }
    auto resolve_highs_auto_threads = []() -> int32_t {
        const unsigned hw = std::thread::hardware_concurrency();
        const unsigned resolved = (std::max(1u, hw) + 1u) / 2u;
        return static_cast<int32_t>(resolved);
    };
    int32_t preproc_thread_limit = 1;
    if (highs_threads_option > 0) {
        if (highs_threads_option > static_cast<HighsInt>(std::numeric_limits<int32_t>::max())) {
            preproc_thread_limit = std::numeric_limits<int32_t>::max();
        } else {
            preproc_thread_limit = static_cast<int32_t>(highs_threads_option);
        }
    } else {
        preproc_thread_limit = resolve_highs_auto_threads();
        // Keep HiGHS and preprocessing on the same default thread value.
        highs.setOptionValue("threads", preproc_thread_limit);
        if (threads_option_explicit) {
            // User provided a non-positive value (e.g. --threads 0): report the
            // resolved runtime value so settings output matches execution.
            accepted_highs_options["threads"] = std::to_string(preproc_thread_limit);
        } else {
            accepted_highs_options.erase("threads");
        }
    }
    preproc_thread_limit = std::max<int32_t>(1, preproc_thread_limit);
    if (threads_option_explicit) {
        accepted_highs_options["threads"] = std::to_string(preproc_thread_limit);
    }

    const unsigned logical_threads = std::max(1u, std::thread::hardware_concurrency());
    const unsigned physical_cores = detect_physical_cores();
    const char* simd_str =
#ifdef __AVX512F__
        ", AVX-512";
#elifdef __AVX2__
        ", AVX2";
#elifdef __AVX__
        ", AVX";
#elifdef __SSE4_2__
        ", SSE4.2";
#else
        "";
#endif
    std::string highs_githash = highs.githash();
    if (highs_githash.empty()) {
        highs_githash = "unknown";
    }
    logger_.log("Running HiGHS {} (git hash: {})", highs.version(), highs_githash);
    logger_.log(
        "Thread count: {} physical cores, {} logical processors, using up to {} "
        "threads{}",
        physical_cores, logical_threads, preproc_thread_limit, simd_str);

    const auto label_rows = preprocess::parse_label_rows(labeling_rows);
    // The in-tree labelings (#115, #143) and LP-guided heuristic (#260) stop
    // at the solve's time limit; the labelings before HiGHS stop at their
    // share of it (#258), and the stage-4 local search (#143) at its share of
    // what is left when it starts (#259), so HiGHS keeps the rest.
    const preprocess::LabelingDeadline labeling_deadline =
        preprocess::labeling_deadline_after(solve_start, user_time_limit);
    const preprocess::LabelingDeadline preprocess_labeling_deadline =
        preprocess::labeling_deadline_after(solve_start, user_time_limit,
                                            preprocess::kPreprocessLabelingShare);
    std::vector<std::string> nondefault_settings;
    if (random_seed != 0) {
        nondefault_settings.push_back("random_seed=" + std::to_string(random_seed));
    }
    nondefault_settings.emplace_back("presolve=off");
    if (!labeling_elim_bounds) {
        nondefault_settings.emplace_back("labeling_elim_bounds=off");
    }
    if (labeling_max_queue_pops != 1'000'000) {
        nondefault_settings.push_back("labeling_max_queue_pops=" +
                                      std::to_string(labeling_max_queue_pops));
    }
    if (labeling_rows != "first") {
        nondefault_settings.push_back("labeling_rows=" + labeling_rows);
    }
    if (!join_by_load) {
        nondefault_settings.emplace_back("labeling_join=min");
    }
    if (labeling_2cycle) {
        nondefault_settings.emplace_back("labeling_2cycle=on");
    }
    if (!root_ng) {
        nondefault_settings.emplace_back("labeling_root=walk");
    }
    if (root_rows != preprocess::kDefaultRootRows) {
        nondefault_settings.push_back("labeling_root_rows=" + preprocess::ng_rows_name(root_rows));
    }
    if (all_pairs_bounds) {
        nondefault_settings.emplace_back("all_pairs_bounds=on");
    }
    if (!edge_elimination) {
        nondefault_settings.emplace_back("edge_elimination=off");
    }
    if (!edge_elimination_nodes) {
        nondefault_settings.emplace_back("edge_elimination_nodes=off");
    }
    if (!bounds_propagation) {
        nondefault_settings.emplace_back("bounds_propagation=off");
    }
    if (separation_interval != 1) {
        nondefault_settings.push_back("separation_interval=" + std::to_string(separation_interval));
    }
    if (max_cuts_per_round != 10) {
        nondefault_settings.push_back("max_cuts_per_round=" + std::to_string(max_cuts_per_round));
    }
    root_limits.append_nondefault(nondefault_settings);
    if (!heu_ws) {
        nondefault_settings.emplace_back("heu_ws=off");
    }
    if (heu_ws_ls_max_iter != 1000) {
        nondefault_settings.push_back("heu_ws_ls_max_iter=" + std::to_string(heu_ws_ls_max_iter));
    }
    if (!heu_lpg) {
        nondefault_settings.emplace_back("heu_lpg=off");
    }
    if (heu_lpg_strategy != 0) {
        nondefault_settings.push_back("heu_lpg_strategy=" + std::to_string(heu_lpg_strategy));
    }
    if (heu_lpg_node_interval != 200) {
        nondefault_settings.push_back("heu_lpg_node_interval=" +
                                      std::to_string(heu_lpg_node_interval));
    }
    if (heu_lpg_deterministic_restarts != 32) {
        nondefault_settings.push_back("heu_lpg_deterministic_restarts=" +
                                      std::to_string(heu_lpg_deterministic_restarts));
    }
    if (heu_lpg_edge_threshold != 0.1) {
        nondefault_settings.push_back("heu_lpg_edge_threshold=" +
                                      std::to_string(heu_lpg_edge_threshold));
    }
    if (heu_lpg_node_threshold != 0.5) {
        nondefault_settings.push_back("heu_lpg_node_threshold=" +
                                      std::to_string(heu_lpg_node_threshold));
    }
    if (heu_lpg_lp_threshold != 0.1) {
        nondefault_settings.push_back("heu_lpg_lp_threshold=" +
                                      std::to_string(heu_lpg_lp_threshold));
    }
    if (heu_lpg_seed_threshold != 0.3) {
        nondefault_settings.push_back("heu_lpg_seed_threshold=" +
                                      std::to_string(heu_lpg_seed_threshold));
    }
    if (!heu_highs_submip_sec) {
        nondefault_settings.emplace_back("heu_highs_submip_sec=off");
    }
    if (spi_max_dp_size != 15) {
        nondefault_settings.push_back("spi_max_dp_size=" + std::to_string(spi_max_dp_size));
    }
    if (spi_max_seeds != 50) {
        nondefault_settings.push_back("spi_max_seeds=" + std::to_string(spi_max_seeds));
    }
    if (spi_max_grow_candidates != 40) {
        nondefault_settings.push_back("spi_max_grow_candidates=" +
                                      std::to_string(spi_max_grow_candidates));
    }
    if (branch_hyper != "off") {
        nondefault_settings.push_back("branch_hyper=" + branch_hyper);
    }
    if (preproc_fast_restarts != 12) {
        nondefault_settings.push_back("preproc_fast_restarts=" +
                                      std::to_string(preproc_fast_restarts));
    }
    if (cutoff < std::numeric_limits<double>::infinity()) {
        nondefault_settings.push_back("cutoff=" + std::to_string(cutoff));
    }
    if (heu_lpg_budget_ms != 0.0) {
        nondefault_settings.push_back("heu_lpg_budget_ms=" + std::to_string(heu_lpg_budget_ms));
    }
    if (separation_tol != sep::kDefaultFracTol) {
        nondefault_settings.push_back("separation_tol=" + std::to_string(separation_tol));
    }
    if (rc_settings.strategy != RCFixingStrategy::adaptive) {
        auto rc_str = [](RCFixingStrategy s) -> const char* {
            switch (s) {
                case RCFixingStrategy::root_only:
                    return "root_only";
                case RCFixingStrategy::on_ub_improvement:
                    return "on_ub_improvement";
                case RCFixingStrategy::periodic:
                    return "periodic";
                case RCFixingStrategy::adaptive:
                    return "adaptive";
                default:
                    return "off";
            }
        };
        nondefault_settings.push_back(std::string("rc_fixing=") + rc_str(rc_settings.strategy));
        if (rc_settings.periodic_interval != 100) {
            nondefault_settings.push_back("rc_fixing_interval=" +
                                          std::to_string(rc_settings.periodic_interval));
        }
        if (rc_settings.fix_to_one) {
            nondefault_settings.emplace_back("rc_fixing_to_one=on");
        }
    }
    if (rc_settings.ng) {
        nondefault_settings.emplace_back("rc_fixing_labeling=ng");
    }
    cut_flags.append_nondefault(nondefault_settings);
    if (capacity_cut_rows != "all") {
        nondefault_settings.push_back("capacity_cut_rows=" + capacity_cut_rows);
    }
    if (max_cuts_sec != -1) {
        nondefault_settings.push_back("max_cuts_sec=" + std::to_string(max_cuts_sec));
    }
    if (max_cuts_rci != -1) {
        nondefault_settings.push_back("max_cuts_rci=" + std::to_string(max_cuts_rci));
    }
    if (max_cuts_multistar != -1) {
        nondefault_settings.push_back("max_cuts_multistar=" + std::to_string(max_cuts_multistar));
    }
    if (max_cuts_comb != -1) {
        nondefault_settings.push_back("max_cuts_comb=" + std::to_string(max_cuts_comb));
    }
    if (max_cuts_rglm != -1) {
        nondefault_settings.push_back("max_cuts_rglm=" + std::to_string(max_cuts_rglm));
    }
    if (max_cuts_spi != -1) {
        nondefault_settings.push_back("max_cuts_spi=" + std::to_string(max_cuts_spi));
    }
    for (const auto& [k, v] : accepted_highs_options) {
        nondefault_settings.push_back(std::string(k).append("=").append(v));
    }

    const int32_t source = problem_.source();
    const int32_t target = problem_.target();
    const int32_t n = problem_.num_nodes();
    const int32_t m = problem_.num_edges();
    const std::string settings_summary = join_tokens(nondefault_settings);
    const std::string solve_label = problem_.name.empty() ? std::string("instance") : problem_.name;
    logger_.log("Solving {} {} with:", solve_label,
                problem_.is_tour() ? "tour problem" : "path problem");
    if (problem_.is_tour()) {
        logger_.log("  {} nodes, {} edges, tour through node {}", n, m, source);
    } else {
        logger_.log("  {} nodes, {} edges, path from node {} to node {}", n, m, source, target);
    }
    logger_.log("  Settings  : {}", settings_summary);

    // When cutoff is provided, set HiGHS objective_bound for node pruning.
    // This sets the initial upper_limit in the MIP solver, enabling pruning
    // of nodes whose LP bound exceeds the cutoff.
    // When heuristics are disabled, turn off HiGHS internal MIP heuristics.
    if (cutoff < std::numeric_limits<double>::infinity()) {
        highs.setOptionValue("objective_bound", cutoff);
    }
    // Note: HiGHS internal heuristics (mip_heuristic_effort) are controlled
    // separately via the HiGHS option passthrough, not by heu_ws.
    // Enforce disabled presolve even if user passed --presolve.
    highs.setOptionValue("presolve", "off");

    // Honor user output preference for HiGHS logging (single-source output).
    highs.setOptionValue("output_flag", output_flag);
    if (output_flag) {
#ifdef _WIN32
        constexpr const char* kNullLogPath = "NUL";
#else
        constexpr const char* kNullLogPath = "/dev/null";
#endif
        // Route HiGHS logging through callback so we can filter specific lines.
        highs.setOptionValue("log_file", kNullLogPath);
        highs.setOptionValue("log_to_console", false);
    }

    // Deterministic staged preprocessing:
    // 1) Stage-1 bounds (parallel forward/backward)
    // 2) Construction seeds (1/2-customer)
    // 3) Local search on top seeds (parallel)
    // 3.5) Edge elimination from construction UB
    // 4) Reduced local search + deeper ng/DSSR (parallel)
    // 5) Start HiGHS
    // correction = profit(source) when s == t (tour: depot profit
    // double-subtracted)
    double correction = problem_.is_tour() ? problem_.profit(source) : 0.0;

    std::vector<double> fwd_bounds;
    std::vector<double> bwd_bounds;
    // Per-edge elimination bounds (edge_lower_bounds), from stage 1's labelings.
    std::vector<double> edge_lb;
    std::vector<double> all_pairs;
    heuristic::HeuristicResult warm_start{{}, std::numeric_limits<double>::infinity()};
    double warm_start_ub = std::numeric_limits<double>::infinity();
    int32_t stage3_elim_edges = 0;
    double stage3_elim_ratio = 0.0;
    int32_t stage5_elim_edges = 0;
    double stage5_elim_ratio = 0.0;

    // Use cutoff as UB when provided (known optimal for prove-only mode)
    if (cutoff < std::numeric_limits<double>::infinity()) {
        warm_start_ub = cutoff;
    }

    auto compute_all_pairs = [&] {
        all_pairs = all_pairs_lower_bounds(problem_, logger_, label_rows, labeling_max_queue_pops,
                                           preprocess_labeling_deadline, labeling_2cycle,
                                           preproc_thread_limit);
    };

    {
        Timer stage1_timer;
        if (labeling_elim_bounds) {
            logger_.log("Lower bounds calculation:");
            logger_.log("  capacity-aware labeling (source={}, target={})", source, target);
            preprocess::LabelingStats fwd_stats;
            preprocess::LabelingStats bwd_stats;
            preprocess::LabelFronts fwd_fronts;
            preprocess::LabelFronts bwd_fronts;
            if (source != target) {
                std::jthread t_fwd([&] {
                    fwd_bounds = preprocess::labeling_from(
                        problem_, source, labeling_max_queue_pops, label_rows, -1, &fwd_stats,
                        preprocess_labeling_deadline, labeling_2cycle,
                        join_by_load ? &fwd_fronts : nullptr);
                });
                bwd_bounds = preprocess::labeling_from(
                    problem_, target, labeling_max_queue_pops, label_rows, -1, &bwd_stats,
                    preprocess_labeling_deadline, labeling_2cycle,
                    join_by_load ? &bwd_fronts : nullptr);
            } else {
                fwd_bounds = preprocess::labeling_from(
                    problem_, source, labeling_max_queue_pops, label_rows, -1, &fwd_stats,
                    preprocess_labeling_deadline, labeling_2cycle,
                    join_by_load ? &fwd_fronts : nullptr);
                bwd_bounds = fwd_bounds;
            }
            if (label_rows == preprocess::LabelRows::kVector) {
                logger_.log("  vector labels: fwd={} bwd={}", fwd_stats.labels,
                            source != target ? bwd_stats.labels : fwd_stats.labels);
            }
            const bool timed_out = fwd_stats.timed_out || bwd_stats.timed_out;
            const bool walk_failed = fwd_bounds.empty() || bwd_bounds.empty();
            if (walk_failed) {
                // An empty side ran row 0 alone, so its own flag says why it
                // stopped; the other side's may be a later row's.
                if ((fwd_bounds.empty() && fwd_stats.timed_out) ||
                    (bwd_bounds.empty() && bwd_stats.timed_out)) {
                    logger_.log("  labeling stopped at half the time_limit");
                } else {
                    logger_.log("  labeling budget exhausted ({} pops)", labeling_max_queue_pops);
                }
                fwd_bounds.clear();
                bwd_bounds.clear();
                // Reduced-cost fixing and all pairs would start the labeling
                // that just failed again, the first in the tree with no limit
                // but the solve's (#251): off, whatever ng-paths give below.
                all_pairs_bounds = false;
                rc_settings.strategy = RCFixingStrategy::off;
            } else {
                if (timed_out) {
                    logger_.log(
                        "  later rows' labeling stopped at half the time_limit — their bounds "
                        "dropped");
                }
                // The fronts are filled only under join_by_load; empty ones join nothing.
                edge_lb = preprocess::edge_lower_bounds(
                    problem_, fwd_bounds, bwd_bounds, correction, &fwd_fronts,
                    source != target ? &bwd_fronts : &fwd_fronts, preprocess_labeling_deadline);
            }
            if (root_ng) {
                // Last, in what the walk labelings leave of their share of the
                // limit, so that none of them has less time for it (#251).
                if (all_pairs_bounds) {
                    compute_all_pairs();
                }
                auto ng = preprocess::ng_root_bounds(problem_, labeling_max_queue_pops,
                                                     preprocess_labeling_deadline, root_rows);
                if (ng.empty()) {
                    logger_.log("  ng-path labeling {}{}",
                                ng.timed_out ? "stopped at half the time_limit" : "gave no bounds",
                                walk_failed ? "" : " — keeping the walk labeling's");
                } else {
                    fwd_bounds = std::move(ng.f);
                    bwd_bounds = std::move(ng.b);
                    edge_lb = std::move(ng.edge_lb);
                    if (walk_failed) {
                        logger_.log(
                            "  bounds from ng-paths alone — no all_pairs_bounds, rc_fixing");
                    }
                }
            }
            if (fwd_bounds.empty()) {
                logger_.log("  no bounds — disabling bounds-dependent features");
                labeling_elim_bounds = false;
                edge_elimination = false;
                edge_elimination_nodes = false;
                bounds_propagation = false;
            } else {
                logger_.log(
                    "  fwd_reachable={}/{}  bwd_reachable={}/{}  fwd[target]={}  "
                    "time={:.3f}s",
                    count_finite_bounds(fwd_bounds), n, count_finite_bounds(bwd_bounds), n,
                    (target >= 0 && target < n && target < static_cast<int32_t>(fwd_bounds.size()))
                        ? fwd_bounds[static_cast<size_t>(target)]
                        : std::numeric_limits<double>::infinity(),
                    stage1_timer.elapsed_seconds());
            }
        } else {
            // No log when bounds skipped (matches PR #49 style)
        }
        heuristic::ConstructionPool construction_pool;
        heuristic::HeuristicResult construction_start{{}, std::numeric_limits<double>::infinity()};
        heuristic::HeuristicResult ls_stage4{{}, std::numeric_limits<double>::infinity()};
        double construction_ub = std::numeric_limits<double>::infinity();
        std::vector<bool> stage3_edge_active;
        logger_.log("Construction heuristic:");
        Timer stage2_timer;

        if (heu_ws) {
            const int32_t candidate_cap =
                std::max<int32_t>(preproc_fast_restarts, preproc_thread_limit);
            construction_pool = heuristic::build_construction_pool(problem_, candidate_cap);
            construction_start = heuristic::best_construction_solution(problem_, construction_pool);
            if (has_feasible_heuristic(construction_start)) {
                construction_ub = construction_start.objective;
                warm_start = construction_start;
                logger_.log("  ub={}  candidates={}  time={:.3f}s", construction_ub,
                            static_cast<int32_t>(construction_pool.candidates.size()),
                            stage2_timer.elapsed_seconds());
            } else {
                logger_.log("  no feasible incumbent  time={:.3f}s",
                            stage2_timer.elapsed_seconds());
            }
        } else {
            logger_.log("  skipped (heu_ws=false)  time={:.3f}s", stage2_timer.elapsed_seconds());
        }

        if (cutoff >= std::numeric_limits<double>::infinity()) {
            warm_start_ub = has_feasible_heuristic(warm_start)
                                ? warm_start.objective
                                : std::numeric_limits<double>::infinity();
        } else if (has_feasible_heuristic(warm_start)) {
            warm_start_ub = std::min(warm_start_ub, warm_start.objective);
        }

        logger_.log("Preprocess:");
        Timer stage3_timer;
        if (edge_elimination && std::isfinite(construction_ub) && !edge_lb.empty()) {
            auto eliminated = preprocess::edge_elimination(problem_, edge_lb, construction_ub);
            stage3_elim_edges =
                static_cast<int32_t>(std::count(eliminated.begin(), eliminated.end(), true));
            stage3_elim_ratio =
                (m > 0) ? static_cast<double>(stage3_elim_edges) / static_cast<double>(m) : 0.0;
            stage3_edge_active.assign(static_cast<size_t>(m), true);
            for (int32_t e = 0; e < m; ++e) {
                if (eliminated[static_cast<size_t>(e)]) {
                    stage3_edge_active[static_cast<size_t>(e)] = false;
                }
            }
            logger_.log("  eliminated={}/{} ({:.1f}%)  time={:.3f}s", stage3_elim_edges, m,
                        100.0 * stage3_elim_ratio, stage3_timer.elapsed_seconds());
        } else {
            logger_.log(
                "  skipped (edge_elimination={}, finite_ub={}, have_bounds={})  "
                "time={:.3f}s",
                edge_elimination ? "true" : "false",
                std::isfinite(construction_ub) ? "true" : "false",
                (!fwd_bounds.empty() && !bwd_bounds.empty()) ? "true" : "false",
                stage3_timer.elapsed_seconds());
        }

        if (all_pairs_bounds) {
            if (!root_ng) {
                compute_all_pairs();
            }
            if (!all_pairs.empty()) {
                // The same bounds again after a walk root labeling, but the ng
                // ones are others and mostly higher: keep the higher of each.
                auto take_row = [&](std::vector<double>& bounds, int32_t root) {
                    const auto row = std::span(all_pairs).subspan(
                        static_cast<size_t>(root) * static_cast<size_t>(n), static_cast<size_t>(n));
                    for (size_t v = 0; v < row.size(); ++v) {
                        bounds[v] = root_ng ? std::max(bounds[v], row[v]) : row[v];
                    }
                };
                take_row(fwd_bounds, source);
                take_row(bwd_bounds, target);
                // Stage 5 and the bridge then see the bound from these f and b too.
                preprocess::raise_edge_lower_bounds(edge_lb, problem_, fwd_bounds, bwd_bounds,
                                                    correction);
            }
        }

        logger_.log("Local search:");
        Timer stage4_timer;
        if (heu_ws && !construction_pool.candidates.empty()) {
            const int64_t scaled_starts = static_cast<int64_t>(preproc_thread_limit) *
                                          static_cast<int64_t>(kWarmStartLsStartsPerThread);
            const int32_t starts_from_threads = static_cast<int32_t>(
                std::clamp<int64_t>(scaled_starts, 1, std::numeric_limits<int32_t>::max()));
            const int32_t requested_starts =
                std::max<int32_t>(preproc_fast_restarts, starts_from_threads);
            logger_.log("  starts={}  max_iter_per_start={}", requested_starts, heu_ws_ls_max_iter);
            logger_.log("  starts iter_accum           ub impr     time");
            heuristic::WarmStartProgressOptions progress_opts;
            progress_opts.report_every_starts = 32;
            progress_opts.report_on_ub_improvement = true;
            auto progress_cb = [&](const heuristic::WarmStartProgressSnapshot& snap) {
                logger_.log("  {:>6} {:>10} {:>12.6g} {:>4} {:>8.3f}s", snap.starts_done,
                            snap.ls_iterations_total, snap.best_objective, snap.ub_improvements,
                            stage4_timer.elapsed_seconds());
            };
            ls_stage4 = heuristic::run_local_search_from_pool(
                problem_, construction_pool, requested_starts, heu_ws_ls_max_iter,
                preproc_thread_limit, stage3_edge_active, &progress_opts, progress_cb, true,
                preprocess::share_of_time_left(std::chrono::steady_clock::now(), labeling_deadline,
                                               preprocess::kWarmStartLsShare));
        } else {
            logger_.log("  skipped (heu_ws=false or candidates=0)  time={:.3f}s",
                        stage4_timer.elapsed_seconds());
        }

        if (has_feasible_heuristic(ls_stage4) &&
            (!has_feasible_heuristic(warm_start) ||
             ls_stage4.objective + 1e-9 < warm_start.objective)) {
            warm_start = std::move(ls_stage4);
        }

        if (cutoff >= std::numeric_limits<double>::infinity()) {
            warm_start_ub = has_feasible_heuristic(warm_start)
                                ? warm_start.objective
                                : std::numeric_limits<double>::infinity();
        } else if (has_feasible_heuristic(warm_start)) {
            warm_start_ub = std::min(warm_start_ub, warm_start.objective);
        }
        logger_.log("Preprocess restart:");
        Timer stage5_timer;
        if (edge_elimination && std::isfinite(warm_start_ub) &&
            warm_start_ub < construction_ub - 1e-9 && !edge_lb.empty()) {
            auto eliminated = preprocess::edge_elimination(problem_, edge_lb, warm_start_ub);
            stage5_elim_edges =
                static_cast<int32_t>(std::count(eliminated.begin(), eliminated.end(), true));
            stage5_elim_ratio =
                (m > 0) ? static_cast<double>(stage5_elim_edges) / static_cast<double>(m) : 0.0;
            logger_.log("  eliminated={}/{} ({:.1f}%)  time={:.3f}s", stage5_elim_edges, m,
                        100.0 * stage5_elim_ratio, stage5_timer.elapsed_seconds());
        } else if (edge_elimination && std::isfinite(warm_start_ub)) {
            logger_.log("  skipped (ub not improved)  time=0.000s");
        } else {
            logger_.log(
                "  skipped (edge_elimination={}, finite_ub={}, have_bounds={})  "
                "time={:.3f}s",
                edge_elimination ? "true" : "false",
                std::isfinite(warm_start_ub) ? "true" : "false",
                (!fwd_bounds.empty() && !bwd_bounds.empty()) ? "true" : "false",
                stage5_timer.elapsed_seconds());
        }
    }
    std::vector<int8_t> fixed_y(static_cast<size_t>(n), static_cast<int8_t>(-1));
    HiGHSBridge bridge(problem_, highs, logger_, separation_tol);
    bridge.set_separation_interval(separation_interval);
    bridge.set_threads(preproc_thread_limit);
    bridge.set_max_cuts_per_round(max_cuts_per_round);
    bridge.set_submip_separation(heu_highs_submip_sec);
    bridge.set_root_separation_limits(root_limits.rounds, root_limits.stall);
    bridge.set_upper_bound(warm_start_ub);
    bridge.set_cutoff(cutoff);
    bridge.set_rc_fixing(rc_settings);
    bridge.set_labeling_max_queue_pops(labeling_max_queue_pops);
    bridge.set_label_rows(label_rows);
    bridge.set_labeling_deadline(labeling_deadline);
    bridge.set_edge_elimination(edge_elimination);
    bridge.set_edge_elimination_nodes(edge_elimination_nodes);
    bridge.set_heuristic_node_interval(heu_lpg_node_interval);
    bridge.set_heuristic_deterministic_restarts(heu_lpg_deterministic_restarts);
    bridge.set_fixed_y(fixed_y);
    if (max_cuts_sec >= 0) {
        bridge.set_separator_max_cuts("SEC", max_cuts_sec);
    }
    if (max_cuts_rci >= 0) {
        bridge.set_separator_max_cuts("RCI", max_cuts_rci);
    }
    if (max_cuts_multistar >= 0) {
        bridge.set_separator_max_cuts("Multistar", max_cuts_multistar);
    }
    if (max_cuts_comb >= 0) {
        bridge.set_separator_max_cuts("Comb", max_cuts_comb);
    }
    if (max_cuts_rglm >= 0) {
        bridge.set_separator_max_cuts("RGLM", max_cuts_rglm);
    }
    if (max_cuts_spi >= 0) {
        bridge.set_separator_max_cuts("SPI", max_cuts_spi);
    }

    bridge.set_labeling_bounds(std::move(fwd_bounds), std::move(bwd_bounds), correction);
    bridge.set_edge_lower_bounds(std::move(edge_lb));
    if (all_pairs_bounds) {
        bridge.set_all_pairs_bounds(std::move(all_pairs));
    }

    // Add separators (same default families for tour and s-t path).
    if (cut_flags.enable_sec) {
        bridge.add_separator(std::make_unique<sep::SECSeparator>());
    }
    if (cut_flags.enable_rci) {
        bridge.add_separator(std::make_unique<sep::RCISeparator>(
            sep::parse_capacity_rows(capacity_cut_rows), cut_flags.capacity_cut_surrogate,
            cut_flags.capacity_cut_edge_rows));
    }
    if (cut_flags.enable_multistar) {
        bridge.add_separator(std::make_unique<sep::MultistarSeparator>(
            sep::parse_capacity_rows(capacity_cut_rows), cut_flags.multistar_largest_side,
            cut_flags.capacity_cut_edge_rows, cut_flags.multistar_side_components));
    }
    if (cut_flags.enable_rglm) {
        bridge.add_separator(std::make_unique<sep::RGLMSeparator>(
            sep::parse_capacity_rows(capacity_cut_rows), cut_flags.capacity_cut_surrogate,
            cut_flags.capacity_cut_edge_rows));
    }
    if (cut_flags.enable_comb) {
        bridge.add_separator(std::make_unique<sep::CombSeparator>());
    }
    if (all_pairs_bounds && cut_flags.enable_spi) {
        auto spi = std::make_unique<sep::SPISeparator>();
        spi->set_max_dp_size(spi_max_dp_size);
        spi->set_max_seeds(spi_max_seeds);
        spi->set_max_grow_candidates(spi_max_grow_candidates);
        bridge.add_separator(std::move(spi));
    }
    if (cut_flags.enable_cycle_cover) {
        bridge.add_separator(std::make_unique<sep::CycleCoverSeparator>(problem_));
    }
    if (cut_flags.enable_path_ineq) {
        bridge.add_separator(std::make_unique<sep::PathInequalitySeparator>(problem_));
    }

    // Hyperplane branching through auxiliary integer columns, which HiGHS
    // branches on as on any column (#137).
    if (branch_hyper != "off") {
        const detail::HyperplaneCandidates hyperplanes(problem_, bridge.y_offset(), branch_hyper);
        for (int32_t k : hyperplanes.skipped_rows()) {
            logger_.log(
                "Warning: capacity row {} has non-integer demands, so branch_hyper={} adds no "
                "demand or cluster hyperplanes for it",
                k, branch_hyper);
        }
        bridge.set_hyperplanes(hyperplanes.columns());
    }
    bridge.build_formulation();

    bridge.install_separators();
    bridge.set_bounds_propagation(bounds_propagation);
    bridge.install_propagator();
    bridge.set_heuristic_callback(heu_lpg);
    bridge.set_heuristic_budget_ms(heu_lpg_budget_ms);
    bridge.set_heuristic_deadline(labeling_deadline);  // the solve's time limit (#260)
    bridge.set_heuristic_strategy(heu_lpg_strategy);
    bridge.set_heu_lpg_edge_threshold(heu_lpg_edge_threshold);
    bridge.set_heu_lpg_node_threshold(heu_lpg_node_threshold);
    bridge.set_heu_lpg_lp_threshold(heu_lpg_lp_threshold);
    bridge.set_heu_lpg_seed_threshold(heu_lpg_seed_threshold);
    bridge.install_heuristic_callback();

    // Only a tour at or below the cutoff is accepted (#196), and HiGHS takes a
    // setSolution() start above it as its incumbent, so such a warm start goes
    // nowhere: the answer must not depend on heu_lpg's route for it.
    const bool warm_start_known = heu_ws && has_feasible_heuristic(warm_start);
    if (warm_start_known && !bridge.within_cutoff(warm_start.objective)) {
        logger_.log(
            "Warning: the best heuristic tour ({}) is above the cutoff ({}); only tours at or "
            "below the cutoff are accepted",
            warm_start.objective, cutoff);
    }
    if (warm_start_known && bridge.within_cutoff(warm_start.objective)) {
        std::vector<double> start_values = std::move(warm_start.col_values);
        bridge.complete_solution(start_values);  // z = a . y on the hyperplane columns
        // When the LP-guided heuristic is active it injects solutions through
        // kCallbackMipUserSolution. Combining that with HiGHS setSolution()
        // corrupts the 1.15 search (wrong proven optima), so then the bridge
        // routes the warm-start through the same callback instead, and only
        // without it does the warm start go to setSolution().
        if (!heu_lpg) {
            HighsSolution start;
            start.value_valid = true;
            start.col_value = start_values;
            highs.setSolution(start);
        }
        // The bridge keeps it either way, to report it should HiGHS stop
        // before taking it as its incumbent (#195).
        bridge.set_warm_start_solution(std::move(start_values));
    }

    const double pre_highs_seconds = timer.elapsed_seconds();
    // Adjust time_limit to account for preprocessing time already spent.
    if (user_time_limit > 0.0) {
        double remaining = user_time_limit - pre_highs_seconds;
        remaining = std::max(remaining, 0.1);  // give HiGHS at least 0.1s
        highs.setOptionValue("time_limit", remaining);
    }
    logger_.log("HiGHS start offset (preprocessing): {:.3f}s", pre_highs_seconds);
    // HiGHS keeps one task scheduler per calling thread, sized by the first
    // run on it, and a later run asking for another `threads` value fails
    // (#141). Solves on one thread run one after another, so dropping the
    // scheduler here is safe: run() builds a fresh one with this solve's count.
    Highs::resetThreadScheduler(true);
    const HighsStatus run_status = highs.run();
    const double total_elapsed_seconds = timer.elapsed_seconds();
    logger_.log("Total elapsed (preprocessing + HiGHS): {:.3f}s", total_elapsed_seconds);

    // Clear static callbacks/state to avoid leaking between solves
    HighsUserSeparator::clearCallback();

    // On a kError return HiGHS invalidates its info and solution (in
    // Highs::returnFromOptimizeModel, kMemoryLimit included), so there is no
    // incumbent to extract, and extract_result would read the kNotset an early
    // failure leaves as an interrupted run and index an empty col_value.
    if (run_status == HighsStatus::kError) {
        // HiGHS logs the cause itself.
        logger_.log("Error: HiGHS run failed");
        SolveResult failed;
        failed.status = SolveResult::Status::Error;
        failed.time_seconds = total_elapsed_seconds;
        failed.hyperplane_columns = bridge.num_hyperplane_columns();
        return failed;
    }

    auto result = bridge.extract_result();
    result.time_seconds = total_elapsed_seconds;
    result.hyperplane_columns = bridge.num_hyperplane_columns();

    return result;
}

}  // namespace cptp
