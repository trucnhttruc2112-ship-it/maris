#include "nestra/io.hpp"
#include "nestra/solver.hpp"
#include "nestra/validator.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <nlohmann/json.hpp>
#include <sstream>
#include <string>

using namespace nestra;
using json = nlohmann::json;

static void print_usage(const char* prog) {
    std::cerr << "NESTRA AI — IT Hackathon 2026 Standalone Nesting Solver\n"
              << "Usage:\n"
              << "  " << prog << " <input.json> <output.json> [options]\n"
              << "  " << prog << " --validate <input.json> <output.json>\n\n"
              << "Options:\n"
              << "  --mode <fast|balanced|competition|custom>\n"
              << "  --time <seconds>       Time limit (default: mode budget, max 118)\n"
              << "  --clearance <mm>       Internal clearance margin (default: 1.0005)\n"
              << "  --seed <uint64>        Random seed (default: 42)\n"
              << "  --checkpoint <path>    Atomically write best validated incumbent on each improvement\n"
              << "  --stop-file <path>     Gracefully stop when sentinel file exists (keeps best)\n"
              << "  --telemetry            Emit live JSON progress events to stderr\n"
              << "  --profile              Print phase-by-phase timing breakdown to stderr\n"
              << "  --diag                 Print stagnation & search diversity JSON diagnostics to stderr\n"
              << "  --pretty               Pretty-print output JSON\n"
              << "  --no-smart-angles      Disable adaptive rotation search (baseline ablation)\n"
              << "  --no-contact           Disable contact/slide placement (baseline ablation)\n"
              << "  --no-motifs            Disable pair motif nesting (ablation)\n"
              << "  --no-compaction        Disable local compaction (ablation)\n"
              << "  --no-alns              Disable ALNS destroy-and-repair (ablation)\n"
              << "  --no-specialized       Disable specialized geometry dispatchers (ablation)\n"
              << "  --no-strip-pack        Disable strip-packing transformation (ablation)\n"
              << "  --no-overlap-min       Disable continuous overlap minimization n+1 search (ablation)\n"
              << "  --no-nfp               Disable Minkowski NFP boundary-intersection search (ablation)\n"
              << "  --nfp-convex-only      Use convex-hull NFP only (disable concave decomposition)\n"
              << "  --nfp-fast             Use fast approximate NFP decomposition (36v/5c)\n"
              << "  --no-cavity-fill       Disable V7 large-first strip-compact + cavity fill\n"
              << "  --slice-ms <ms>        Worker search slice (default: 5000; 0=adaptive)\n"
              << "  --alns-slice-ms <ms>   ALNS slice cap in Worker 2 (default: 800)\n"
              << "  --overlap-moves <N>    Max GLS moves on final stage (default: 650)\n"
              << "  --alns-destroy-max <f> Max ALNS destruction fraction (default: 0.50)\n"
              << "  --max-variants <N>     Max angle variants per piece type (default: 12)\n"
              << "  --threads <N>          Parallel portfolio threads (0=auto, 1=single-threaded)\n";
}

int main(int argc, char* argv[]) {
    if (argc < 3) {
        print_usage(argv[0]);
        return 1;
    }

    std::string first = argv[1];
    if (first == "--validate") {
        if (argc < 4) {
            print_usage(argv[0]);
            return 1;
        }
        try {
            Instance inst = load_instance_file(argv[2]);
            std::ifstream ifs(argv[3]);
            if (!ifs.is_open()) {
                std::cerr << "Failed to open output JSON: " << argv[3] << "\n";
                return 2;
            }
            std::ostringstream oss;
            oss << ifs.rdbuf();
            ValidationResult vr = validate_output_json_string(inst, oss.str(), kOfficialGap, kOfficialEps);
            json jv = json::array();
            for (const auto& v : vr.violations) {
                jv.push_back({
                    {"code", v.code},
                    {"message", v.message},
                    {"placement_a", v.placement_a},
                    {"placement_b", v.placement_b},
                    {"set_id", v.set_id},
                    {"piece_id", v.piece_id},
                    {"value", v.value},
                });
            }
            json out = {
                {"valid", vr.valid},
                {"num_sets", vr.num_sets},
                {"n_upper", inst.n_upper},
                {"proven_upper_bound", inst.proven_upper_bound},
                {"upper_bound_method", inst.upper_bound_method},
                {"certified_ratio", (inst.proven_upper_bound > 0 ? static_cast<double>(vr.num_sets) / inst.proven_upper_bound : 0.0)},
                {"waste_area", vr.waste_area},
                {"fabric_area", inst.fabric_area()},
                {"utilization", vr.utilization},
                {"placement_count", vr.placement_count},
                {"violations", jv},
            };
            std::cout << out.dump(2) << "\n";
            return vr.valid ? 0 : 1;
        } catch (const std::exception& e) {
            std::cerr << "Validation error: " << e.what() << "\n";
            return 2;
        }
    }

    std::string input_path = argv[1];
    std::string output_path = argv[2];
    SolverConfig cfg = make_mode_config(SolverMode::Competition);
    bool pretty = false;

    for (int i = 3; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--mode" && i + 1 < argc) {
            std::string m = argv[++i];
            if (m == "fast") cfg = make_mode_config(SolverMode::Fast);
            else if (m == "balanced") cfg = make_mode_config(SolverMode::Balanced);
            else if (m == "competition") cfg = make_mode_config(SolverMode::Competition);
            else if (m == "custom") cfg = make_mode_config(SolverMode::Custom);
            else {
                std::cerr << "Unknown mode: " << m << "\n";
                return 1;
            }
        } else if (arg == "--time" && i + 1 < argc) {
            cfg.time_limit_sec = std::stod(argv[++i]);
        } else if (arg == "--clearance" && i + 1 < argc) {
            cfg.clearance = std::stod(argv[++i]);
        } else if (arg == "--seed" && i + 1 < argc) {
            cfg.seed = std::stoull(argv[++i]);
        } else if (arg == "--checkpoint" && i + 1 < argc) {
            cfg.checkpoint_path = argv[++i];
        } else if (arg == "--stop-file" && i + 1 < argc) {
            cfg.stop_file = argv[++i];
        } else if (arg == "--telemetry") {
            cfg.telemetry = true;
        } else if (arg == "--profile") {
            cfg.profile = true;
        } else if (arg == "--diag") {
            cfg.diagnostics = true;
        } else if (arg == "--pretty") {
            pretty = true;
        } else if (arg == "--no-smart-angles") {
            cfg.use_smart_angles = false;
        } else if (arg == "--no-contact") {
            cfg.use_contact_candidates = false;
        } else if (arg == "--no-motifs") {
            cfg.use_pair_motifs = false;
        } else if (arg == "--no-compaction") {
            cfg.use_compaction = false;
        } else if (arg == "--no-alns") {
            cfg.use_alns = false;
        } else if (arg == "--no-specialized") {
            cfg.use_specialized = false;
        } else if (arg == "--no-strip-pack") {
            cfg.use_strip_pack = false;
        } else if (arg == "--no-overlap-min") {
            cfg.use_overlap_min = false;
        } else if (arg == "--no-nfp") {
            cfg.use_nfp = false;
        } else if (arg == "--nfp-convex-only") {
            cfg.nfp_convex_only = true;
        } else if (arg == "--nfp-fast") {
            cfg.nfp_accurate = false;
        } else if (arg == "--no-cavity-fill") {
            cfg.use_cavity_fill = false;
        } else if (arg == "--slice-ms" && i + 1 < argc) {
            cfg.slice_ms = std::max(0, std::stoi(argv[++i]));
        } else if (arg == "--alns-slice-ms" && i + 1 < argc) {
            cfg.alns_slice_ms = std::max(100, std::stoi(argv[++i]));
        } else if (arg == "--overlap-moves" && i + 1 < argc) {
            cfg.overlap_max_moves = std::max(50, std::stoi(argv[++i]));
        } else if (arg == "--alns-destroy-max" && i + 1 < argc) {
            cfg.alns_destroy_max = std::clamp(std::stod(argv[++i]), 0.10, 0.75);
        } else if (arg == "--max-variants" && i + 1 < argc) {
            cfg.max_angle_variants = std::clamp(std::stoi(argv[++i]), 4, 36);
        } else if (arg == "--threads" && i + 1 < argc) {
            cfg.num_threads = std::stoi(argv[++i]);
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            return 1;
        }
    }

    try {
        // End-to-end monotonic process deadline includes parsing, preprocessing, search, validation, serialization!
        const auto proc_start = std::chrono::steady_clock::now();
        const double total_budget = cfg.time_limit_sec;
        Instance inst = load_instance_file(input_path);
        const double parse_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - proc_start).count();
        cfg.time_limit_sec = std::max(0.2, total_budget - parse_sec);
        Solution backup;
        Solution sol = solve_instance(inst, cfg, &backup);

        // Final safety check on serialized output with incumbent recovery before empty fallback
        ValidationResult vr;
        if (!validate_serialized_solution(inst, sol, &vr, kOfficialGap, kOfficialEps)) {
            std::cerr << "[CRITICAL] Final incumbent failed validation! Attempting recovery from previous validated incumbent...\n";
            ValidationResult bvr;
            if (backup.num_sets > 0 && validate_serialized_solution(inst, backup, &bvr, kOfficialGap, kOfficialEps)) {
                sol = std::move(backup);
                sol.num_sets = bvr.num_sets;
                sol.waste_area = bvr.waste_area;
                sol.utilization = bvr.utilization;
                sol.valid = true;
                sol.strategy += "_recovered";
                std::cerr << "[RECOVERED] Restored validated backup incumbent n=" << sol.num_sets << "\n";
            } else {
                std::cerr << "[CRITICAL] No valid non-empty backup available. Falling back to empty valid layout.\n";
                sol.placements.clear();
                sol.num_sets = 0;
                sol.waste_area = inst.fabric_area();
                sol.utilization = 0.0;
                sol.strategy = "safe_empty_fallback";
            }
        }

        const auto ser_t0 = std::chrono::steady_clock::now();
        write_solution_file(output_path, inst, sol, pretty);
        const double ser_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - ser_t0).count();
        const double total_elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - proc_start).count();
        if (cfg.profile) {
            std::cerr << "[PROFILE] parse_ms=" << (parse_sec * 1000.0)
                      << " solve_ms=" << (sol.runtime_sec * 1000.0)
                      << " serialize_ms=" << (ser_sec * 1000.0)
                      << " total_ms=" << (total_elapsed * 1000.0) << "\n";
        }
        const int pub = (inst.proven_upper_bound > 0) ? inst.proven_upper_bound : inst.n_upper;
        const double cert_ratio = (pub > 0) ? (100.0 * static_cast<double>(sol.num_sets) / pub) : 0.0;
        std::cerr << "[RESULT] n=" << sol.num_sets << "/" << inst.n_upper
                  << " proven_ub=" << pub << " (" << inst.upper_bound_method << ")"
                  << " cert=" << cert_ratio << "%"
                  << " WA=" << sol.waste_area
                  << " util=" << (sol.utilization * 100.0) << "%"
                  << " time=" << total_elapsed << "s"
                  << " strategy=" << sol.strategy << "\n";
        return 0;
    } catch (const std::bad_alloc& e) {
        std::cerr << "[ERROR] Out of memory (std::bad_alloc): " << e.what() << "\n";
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "[ERROR] " << e.what() << "\n";
        return 2;
    }
}
