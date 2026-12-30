#include "core/io.h"
#include "Highs.h"
#include "model/model.h"
#include "version.h"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>

// --help prints to stdout; a usage error prints it to stderr.
static void print_usage(const char* prog, std::ostream& out = std::cerr) {
    // All parameter lines use a fixed 42-char left column so descriptions align.
    out << "cptp-solve — Capacitated Profitable Tour Problem solver\n\n"
        << "Usage: " << prog
        << " <instance> [--source <node>] [--target <node>] [--<option> <value> "
           "...]\n"
        << "\nAn instance has m >= 1 capacity rows (row 0 is the first), and a "
           "solution\nsatisfies every row; the options below say which rows each "
           "component uses.\n"
        << "\nBoolean options (shown as true/false) also take 1/0 or on/off, in any "
           "case;\nany other value is an error.\n"
        //
        << "\nGeneral:\n"
        << "  --source <node>                          Source node (overrides "
           "file value)\n"
        << "  --target <node>                          Target node (overrides "
           "file value)\n"
        << "                                           If source != target, "
           "solves s-t path\n"
        << "  --cutoff <value>                         Accept only tours at or "
           "below value (default none)\n"
        << "                                           (Infeasible if no tour is); a "
           "known optimum proves it\n"
        << "  --time_limit <sec>                       Wall-clock limit, "
           "preprocessing included, but HiGHS\n"
        << "                                           gets at least 0.1 s; 0 "
           "or none: no limit (default none)\n"
        << "                                           (the labelings before HiGHS "
           "stop at half of it,\n"
        << "                                           the local search at half of "
           "what is left).\n"
        << "                                           HiGHS checks it only between "
           "its own steps, so a\n"
        << "                                           large instance can end late: "
           "by up to about 10 s at\n"
        << "                                           1000 nodes and 500000 edges, "
           "in its root rounding\n"
        << "  --threads N                              Threads for HiGHS and "
           "cptp's own parallel work\n"
        << "                                           (default: half the "
           "hardware threads, rounded up)\n"
        << "  --random_seed N                          Random seed for HiGHS and "
           "heuristics (default 0)\n"
        << "  --output_flag true/false                 HiGHS console output "
           "(default true)\n"
        //
        << "\nBounds & Preprocessing:\n"
        << "  --labeling_elim_bounds true/false        Capacity-aware labeling "
           "bounds (default true)\n"
        << "                                           When false, disables edge "
           "elim & propagation\n"
        << "  --labeling_max_queue_pops N              Max queue pops per "
           "labeling run\n"
        << "                                           (default 1000000, "
           "0=unlimited)\n"
        << "  --labeling_rows first|all|surrogate|vector\n"
        << "                                           Capacity rows the labeling "
           "bounds use (default first:\n"
        << "                                           row 0; all: row 0 and every "
           "bounded row, combined;\n"
        << "                                           surrogate: row 0 and sum_k "
           "d_k/Q_k; vector: loads on every row)\n"
        << "  --labeling_join min|load                 Edge elimination joins the "
           "labeling halves at\n"
        << "                                           their cheapest labels (min) "
           "or by row-0 load (default load)\n"
        << "  --labeling_2cycle true/false             2-cycle elimination in the "
           "preprocessing single-row\n"
        << "                                           labelings (default false; not "
           "the vector or in-tree RC ones)\n"
        << "  --labeling_root walk|ng                  Labeling behind the root's "
           "bounds (default ng: ng-paths,\n"
        << "                                           after the walk labeling, whose "
           "bounds stay where\n"
        << "                                           ng-paths give none; walk: that "
           "labeling alone, the\n"
        << "                                           one rows, join and 2cycle "
           "above are for)\n"
        << "  --labeling_root_rows first|capacity|edge|both|surrogate\n"
        << "                                           Rows those ng-paths carry (default "
           "edge: the\n"
        << "                                           tightest edge row; first: capacity row 0; "
           "capacity:\n"
        << "                                           the tightest capacity row; both: the "
           "tightest of each;\n"
        << "                                           surrogate: all rows, each times 1/limit; "
           "capacity\n"
        << "                                           row 0 where there is no such row)\n"
        << "  --all_pairs_bounds true/false            All-pairs bounds for "
           "propagation + SPI\n"
        << "                                           (default false)\n"
        << "  --edge_elimination true/false            Edge elimination (default "
           "true, needs bounds)\n"
        << "  --edge_elimination_nodes true/false      Node fixing from "
           "eliminated edges\n"
        << "                                           (default true, needs "
           "bounds)\n"
        //
        << "\nPropagation:\n"
        << "  --bounds_propagation true/false          Bounds-based domain "
           "propagation\n"
        << "                                           (default true, needs "
           "bounds)\n"
        << "  --rc_fixing <strategy>                   Reduced-cost fixing "
           "strategy (default adaptive)\n"
        << "                                           "
           "off|root_only|on_ub_improvement|periodic|adaptive\n"
        << "  --rc_fixing_interval N                   Interval for periodic "
           "strategy (default 100)\n"
        << "  --rc_fixing_to_one true/false            Fix-to-1 for node "
           "variables\n"
        << "                                           (default false, "
           "expensive)\n"
        << "  --rc_fixing_labeling walk|ng             Labeling behind reduced-cost "
           "fixing (default walk:\n"
        << "                                           on the rows of --labeling_rows; "
           "ng: ng-paths under row 0)\n"
        //
        << "\nHeuristics:\n"
        << "  Warm-start (construction + local search):\n"
        << "  --heu_ws true/false                      Enable warm-start "
           "heuristic (default true)\n"
        << "  --heu_ws_ls_max_iter N                   Local search iteration "
           "limit (default 1000)\n"
        << "  --preproc_fast_restarts N                Warm-start construction "
           "pool size\n"
        << "                                           (default 12, raised to the "
           "thread count)\n"
        << "\n"
        << "  LP-guided (B&C callback):\n"
        << "  --heu_lpg true/false                     Enable LP-guided "
           "heuristic (default true)\n"
        << "  --heu_lpg_strategy N                     0=all (default), "
           "1=LP-threshold, 2=RINS, 3=neighborhood\n"
        << "  --heu_lpg_budget_ms N                    Time budget per callback "
           "in ms (default 0 = no limit)\n"
        << "  --heu_lpg_node_interval N                Callback cadence in B&B "
           "nodes (default 200)\n"
        << "  --heu_lpg_deterministic_restarts N       Fixed restarts per "
           "callback (default 32)\n"
        << "  --heu_lpg_edge_threshold X               LP-threshold edge cutoff "
           "(default 0.1)\n"
        << "  --heu_lpg_node_threshold X               LP-threshold node cutoff "
           "(default 0.5)\n"
        << "  --heu_lpg_lp_threshold X                 RINS LP edge cutoff "
           "(default 0.1)\n"
        << "  --heu_lpg_seed_threshold X               Neighborhood seed edge "
           "cutoff (default 0.3)\n"
        << "\n"
        << "  HiGHS sub-MIP:\n"
        << "  --heu_highs_submip_sec true/false        SEC in HiGHS sub-MIPs "
           "(default true)\n"
        //
        << "\nSeparation (global):\n"
        << "  --separation_interval N                  Separate every N-th "
           "callback (default 1)\n"
        << "  --separation_tol X                       Fractional separation "
           "tolerance (default 0.1)\n"
        << "  --max_cuts_per_round N                   Global cut cap: pool all "
           "cuts, sort by\n"
        << "                                           violation, add top N "
           "(default 10, 0=unlimited)\n"
        << "  --max_cuts_<family> N                    One family's cuts per round, "
           "most violated first,\n"
        << "                                           before max_cuts_per_round "
           "(default unlimited, as is 0);\n"
        << "                                           <family>: "
           "sec|rci|multistar|comb|rglm|spi. max_cuts_sec\n"
        << "                                           also caps SEC in HiGHS sub-MIPs, "
           "where the default\n"
        << "                                           is 3 and 0 adds none\n"
        << "  --root_sepa_rounds highs|unlimited|N     Round cap of HiGHS's root "
           "cut loop\n"
        << "                                           (default highs: "
           "2*sqrt(log2 tree size); first root pass only)\n"
        << "                                           The loop also ends on a round "
           "without cuts, which\n"
        << "                                           separation_interval > 1 can "
           "cause\n"
        << "  --root_sepa_stall highs|unlimited|N      Stalled rounds before the "
           "root cut loop\n"
        << "                                           stops (default highs: 3)\n"
        //
        << "\nSeparation (per cut family):\n"
        << "  --enable_<family> true/false             Enable/disable a cut "
           "family\n"
        << "\n"
        << "  --enable_sec true/false                  SEC (default true)\n"
        << "  --enable_rci true/false                  RCI (default true)\n"
        << "  --enable_multistar true/false            Multistar (default true)\n"
        << "  --enable_comb true/false                 Comb (default false)\n"
        << "  --enable_rglm true/false                 RGLM (default false)\n"
        << "  --enable_cycle_cover true/false          Cycle cover cuts of the edge "
           "resource rows\n"
           "                                           (default false)\n"
        << "  --enable_path_ineq true/false            Path inequalities of the edge "
           "resource rows\n"
           "                                           (default false)\n"
        << "  --capacity_cut_rows all|most_violated|first\n"
           "                                           Capacity rows RCI, multistar "
           "and RGLM cuts come from (default all:\n"
           "                                           every row with 0 < Q < 1e17; "
           "most_violated: per set, the\n"
           "                                           row with the most violated "
           "cut; first: row 0)\n"
        << "  --capacity_cut_surrogate true/false      RCI and RGLM also cut on the "
           "surrogate row\n"
           "                                           sum_k d^k/Q_k of the bounded "
           "rows (default false)\n"
        << "  --capacity_cut_edge_rows true/false      RCI, multistar and RGLM also "
           "cut on a node row\n"
           "                                           derived from each edge "
           "resource row (default false)\n"
           "                                           May pay where an edge "
           "row binds more tightly\n"
           "                                           than in the drone "
           "benchmarks (docs/method.md)\n"
        << "  --multistar_largest_side true/false      Multistar also cuts on each "
           "target's largest\n"
           "                                           depot-target min-cut side "
           "(default true)\n"
        << "  --multistar_side_components true/false   That largest side also keeps "
           "the support's\n"
           "                                           components cut off from "
           "depot and target\n"
           "                                           (default false)\n"
        << "\n"
        << "  SPI (requires --all_pairs_bounds true):\n"
        << "  --enable_spi true/false                  SPI (default false)\n"
        << "  --spi_max_dp_size N                      Largest node set for "
           "exact Held-Karp\n"
        << "                                           lower bound; O(2^N·N²) "
           "(default 15)\n"
        << "  --spi_max_seeds N                        Infeasible pairs to grow "
           "into larger\n"
        << "                                           cuts, most-violated first "
           "(default 50)\n"
        << "  --spi_max_grow_candidates N              High-y nodes tried when "
           "extending a\n"
        << "                                           seed pair (default 40)\n"
        //
        << "\nBranching:\n"
        << "  --branch_hyper <mode>                    Hyperplane branching "
           "mode (default off)\n"
        << "                                           "
           "off|pairs|clusters|demand|cardinality|all\n"
        << "                                           One integer column "
           "z = a.y per\n"
        << "                                           hyperplane, branched on "
           "by HiGHS\n"
        //
        << "\nHiGHS:\n"
        << "  Presolve is always disabled (cptp requires stable column "
           "mapping).\n"
        << "  --parallel off                           One HiGHS search tree: the "
           "same run every time\n"
        << "                                           (HiGHS's default: parallel "
           "when threads > 1)\n"
        << "  --highs_help                             Print all HiGHS options "
           "and exit\n"
        << "  --version                                Print cptp-solve and "
           "HiGHS versions, then exit\n"
        //
        << "\nOutput (stdout; the solver's log comes after the first line, and with\n"
           "--output_flag false only HiGHS's option errors do):\n"
        << "  Instance: <name> (<n> nodes, <e> edges, tour from depot <d>)\n"
        << "                                           or `path <s> -> <t>`, and "
           "`, <m> capacity rows` when m > 1\n"
        << "  Tour: <node> -> <node> -> ... -> <node>  `Path:` for an s-t path; no "
           "nodes without a solution\n"
        << "  Objective: <obj>  Bound: <bound>  Gap: <percent>%  Time: <sec>s  Nodes: "
           "<count>\n"
        << "  then the cut, phase and fixing statistics. The objective is travel "
           "cost minus\n"
        << "  collected profit. Gap is HiGHS's relative gap; at most 0.01% means "
           "optimal\n"
        << "  within HiGHS's default tolerance (mip_rel_gap).\n"
        //
        << "\nExit status:\n"
        << "  0 when the solve ended with a solution: optimal, feasible or at a "
           "limit.\n"
        << "  1 when it ended without one: the instance is infeasible (or no tour "
           "is at or\n"
        << "  below the cutoff), the solve failed,\n"
        << "  or a limit or an interrupt came before any solution (the Tour line "
           "lists\n"
        << "  no nodes, Gap inf); and on bad arguments or a bad instance file, "
           "whose\n"
        << "  message goes to stderr.\n"
        //
        << "\nAny other --key value pair is passed to HiGHS as a HiGHS option "
           "(--highs_help lists\nthem); one HiGHS rejects is ignored, with a "
           "warning in the log.\n";
}

// Prints the cptp-solve version (with git describe) and the bundled HiGHS
// version, to stdout — the same stream HiGHS itself logs to.
static void print_version() {
    std::string highs_githash = highsGithash();
    if (highs_githash.empty()) {
        highs_githash = "unknown";
    }
    std::cout << "cptp-solve " << CPTP_VERSION << " (" << CPTP_GIT_HASH << ")\n"
              << "HiGHS " << highsVersion() << " (git hash: " << highs_githash << ")\n";
}

int main(int argc, char* argv[]) try {
    if (argc < 2) {
        print_usage(argv[0]);
        return 1;
    }

    std::string first_arg = argv[1];
    if (first_arg == "-h" || first_arg == "--help") {
        print_usage(argv[0], std::cout);
        return 0;
    }
    if (first_arg == "--highs_help") {
        Highs highs;
        highs.writeOptions("");
        return 0;
    }
    if (first_arg == "--version") {
        print_version();
        return 0;
    }

    std::filesystem::path instance_path = first_arg;

    // Parse arguments: extract --source/--target, forward rest to HiGHS
    cptp::SolverOptions options;
    int override_source = -1;
    int override_target = -1;

    for (int i = 2; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--source" && i + 1 < argc) {
            try {
                override_source = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid value for --source\n";
                print_usage(argv[0]);
                return 1;
            }
        } else if (arg == "--target" && i + 1 < argc) {
            try {
                override_target = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Error: invalid value for --target\n";
                print_usage(argv[0]);
                return 1;
            }
        } else if (arg == "--highs_help") {
            Highs highs;
            highs.writeOptions("");
            return 0;
        } else if (arg == "--version") {
            print_version();
            return 0;
        } else if (arg.starts_with("--") && i + 1 < argc) {
            options.emplace_back(arg.substr(2), argv[++i]);
        } else {
            std::cerr << "Unknown argument: " << arg << "\n";
            print_usage(argv[0]);
            return 1;
        }
    }

    try {
        auto problem = cptp::io::load(instance_path);

        // Apply CLI overrides for source/target
        if (override_source >= 0 || override_target >= 0) {
            int32_t src = (override_source >= 0) ? override_source : problem.source();
            int32_t tgt = (override_target >= 0) ? override_target : problem.target();

            // Rebuild problem with new source/target
            std::vector<cptp::Edge> edges;
            const auto& g = problem.graph();
            for (auto e : g.edges()) {
                edges.push_back({g.edge_source(e), g.edge_target(e)});
            }
            // Copies first: build() replaces the vectors these refer to.
            auto edge_costs = problem.edge_costs();
            auto profits = problem.profits();
            auto demand_rows = problem.demand_rows();
            auto capacities = problem.capacities();
            auto edge_rows = problem.edge_rows();
            problem.build(problem.num_nodes(), edges, std::move(edge_costs), std::move(profits),
                          std::move(demand_rows), std::move(capacities), src, tgt,
                          std::move(edge_rows));
        }

        std::cout << "Instance: " << problem.name << " (" << problem.num_nodes() << " nodes, "
                  << problem.num_edges() << " edges";
        if (problem.is_tour()) {
            std::cout << ", tour from depot " << problem.source();
        } else {
            std::cout << ", path " << problem.source() << " -> " << problem.target();
        }
        if (problem.num_capacities() > 1) {
            std::cout << ", " << problem.num_capacities() << " capacity rows";
        }
        if (problem.num_edge_rows() > 0) {
            std::cout << ", " << problem.num_edge_rows() << " edge resource row"
                      << (problem.num_edge_rows() > 1 ? "s" : "");
        }
        std::cout << ")\n";

        cptp::Model model;
        model.set_problem(std::move(problem));

        auto result = model.solve(options);

        // Print solution
        std::cout << "\n" << (model.problem().is_tour() ? "Tour" : "Path") << ": ";
        for (size_t i = 0; i < result.tour.size(); ++i) {
            if (i > 0) {
                std::cout << " -> ";
            }
            std::cout << result.tour[i];
        }
        std::cout << "\n";

        std::cout << std::setprecision(15) << "Objective: " << result.objective
                  << "  Bound: " << result.bound << "  Gap: " << (result.gap * 100.0) << "%"
                  << "  Time: " << result.time_seconds << "s"
                  << "  Nodes: " << result.nodes << "\n";

        if (!result.separator_stats.empty()) {
            std::cout << "User cuts: " << result.total_cuts << " (" << result.separation_rounds
                      << " rounds)\n";
            std::cout << std::fixed << std::setprecision(3);
            const std::array<std::string, 6> preferred = {"SEC",  "RCI",  "Multistar",
                                                          "Comb", "RGLM", "SPI"};
            auto print_sep_row = [](const std::string& name, const cptp::SeparatorStats& stats) {
                std::cout << "  " << std::setw(10) << std::left << name << std::right
                          << std::setw(6) << stats.cuts_added << " cuts" << std::setw(6)
                          << stats.rounds_called << " rounds" << std::setw(8) << stats.time_seconds
                          << "s\n";
            };
            for (const auto& name : preferred) {
                auto it = result.separator_stats.find(name);
                if (it != result.separator_stats.end()) {
                    print_sep_row(it->first, it->second);
                }
            }
            for (const auto& [name, stats] : result.separator_stats) {
                if (std::ranges::find(preferred, name) == preferred.end()) {
                    print_sep_row(name, stats);
                }
            }
        }

        // Structured per-phase / fixing-frequency block for the benchmark pipeline.
        // Fixed format (one metric per token) so a regex parser is trivial; printed
        // unconditionally, whether or not the values are zero. The prefixes
        // ("Propagation:"/"RC-fixing:") intentionally differ from the logger's
        // ("Propagator:"/"RC fixing:") so the ^-anchored benchmark parsers in
        // benchmarks/run_*.sh match this block unambiguously — keep them distinct.
        std::cout << std::fixed << std::setprecision(3);
        std::cout << "Phases: separation " << result.separation_time_seconds << "s  propagation "
                  << result.propagator_time_seconds << "s  heuristic "
                  << result.heuristic_time_seconds << "s  rc-fixing " << result.rc_time_seconds
                  << "s\n";
        std::cout << "Propagation: sweep " << result.sweep_fixings << "  chain "
                  << result.chain_fixings << "  node "
                  << (result.sweep_node_fixings + result.chain_node_fixings) << "\n";
        std::cout << "RC-fixing: fix0 " << result.rc_fix0_count << "  fix1 " << result.rc_fix1_count
                  << "\n";

        return result.has_solution() ? 0 : 1;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
} catch (const std::exception& e) {
    // Argument parsing, before the solve's own handler (string copies and
    // allocation can throw there too).
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
}
