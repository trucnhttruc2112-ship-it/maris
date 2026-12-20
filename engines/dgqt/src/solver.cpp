#include "nestra/solver.hpp"

#include "nestra/geometry.hpp"
#include "nestra/io.hpp"
#include "nestra/packing.hpp"
#include "nestra/validator.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <mutex>
#include <nlohmann/json.hpp>
#include <random>
#include <thread>
#include <unordered_set>
#include <vector>

namespace nestra {

namespace {

struct PhaseProfiler {
    double motifs_ms = 0.0;
    double warm_ms = 0.0;
    double exact_ms = 0.0;
    double extend_ms = 0.0;
    double overlap_ms = 0.0;
    double phase1_ms = 0.0;
    double constructive_ms = 0.0;
    double alns_ms = 0.0;
    double validate_ms = 0.0;
    double checkpoint_ms = 0.0;
};

struct SearchDiagnostics {
    uint64_t layouts_seen = 0;
    uint64_t unique_layouts = 0;
    uint64_t duplicate_layouts = 0;
    uint64_t n1_attempts = 0;
    uint64_t overlap_attempts = 0;
    double last_improve_sec = 0.0;
    std::vector<nlohmann::json> improvements;
    std::unordered_set<uint64_t> seen_sigs;

    void record_layout(const Instance& inst, const std::vector<Placement>& pls) {
        if (pls.empty()) return;
        layouts_seen++;
        const uint64_t sig = compute_layout_signature(inst, pls);
        if (seen_sigs.size() < 20000) {
            if (seen_sigs.insert(sig).second) unique_layouts++;
            else duplicate_layouts++;
        } else {
            if (seen_sigs.count(sig)) duplicate_layouts++;
            else unique_layouts++;
        }
    }
};

inline double ms_since(SteadyClock::time_point t0) {
    return std::chrono::duration<double, std::milli>(SteadyClock::now() - t0).count();
}

} // namespace

SolverConfig make_mode_config(SolverMode mode, double custom_time_sec) {
    SolverConfig cfg;
    cfg.mode = mode;
    cfg.clearance = 1.0001;
    switch (mode) {
        case SolverMode::Fast:
            cfg.time_limit_sec = 3.0;
            cfg.max_angle_variants = 8;
            break;
        case SolverMode::Balanced:
            cfg.time_limit_sec = 15.0;
            cfg.max_angle_variants = 12;
            break;
        case SolverMode::Competition:
            cfg.time_limit_sec = 110.0;
            cfg.max_angle_variants = 12;
            break;
        case SolverMode::Custom:
            cfg.time_limit_sec = std::clamp(custom_time_sec, 0.2, 118.0);
            cfg.max_angle_variants = 12;
            break;
    }
    return cfg;
}

static bool try_accept_incumbent(const Instance& orig_inst,
                                 const std::vector<Placement>& candidate_placements,
                                 int candidate_n,
                                 const std::string& strategy,
                                 double elapsed_sec,
                                 Solution& best,
                                 Solution* prev_valid_best,
                                 PackStats& stats,
                                 const SolverConfig& cfg,
                                 PhaseProfiler& prof) {
    if (candidate_n <= best.num_sets) return false;
    Solution cand;
    cand.placements = candidate_placements;
    cand.num_sets = candidate_n;
    cand.strategy = strategy;
    cand.runtime_sec = elapsed_sec;

    const auto vt0 = SteadyClock::now();
    ValidationResult vr;
    const bool ok = validate_serialized_solution(orig_inst, cand, &vr, kOfficialGap, kOfficialEps);
    prof.validate_ms += ms_since(vt0);

    if (!ok) {
        std::cerr << "[WARN] Candidate from " << strategy << " (n=" << candidate_n
                  << ") failed serialized validation: "
                  << (vr.violations.empty() ? "unknown" : vr.violations[0].message) << "\n";
        return false;
    }

    if (vr.num_sets > best.num_sets) {
        if (prev_valid_best && best.num_sets > 0 && best.valid) {
            *prev_valid_best = best;
        }
        cand.num_sets = vr.num_sets;
        cand.waste_area = vr.waste_area;
        cand.utilization = vr.utilization;
        cand.valid = true;
        best = std::move(cand);
        stats.improvements++;

        if (!cfg.checkpoint_path.empty()) {
            const auto ct0 = SteadyClock::now();
            try {
                write_solution_file_atomic(cfg.checkpoint_path, orig_inst, best, false);
            } catch (const std::exception& e) {
                std::cerr << "[WARN] Checkpoint write failed: " << e.what() << "\n";
            }
            prof.checkpoint_ms += ms_since(ct0);
        }

        if (cfg.telemetry) {
            emit_telemetry_json(elapsed_sec, best.num_sets, best.waste_area, best.utilization,
                                orig_inst.proven_upper_bound > 0 ? orig_inst.proven_upper_bound : orig_inst.n_upper,
                                strategy, stats.candidates_evaluated, stats.improvements,
                                "improvement");
        }
        return true;
    }
    return false;
}

Solution solve_instance(const Instance& orig_inst, const SolverConfig& cfg, Solution* out_backup) {
    const auto t_start = SteadyClock::now();
    const bool all_circles = !orig_inst.pieces.empty() &&
                             std::all_of(orig_inst.pieces.begin(), orig_inst.pieces.end(),
                                         [](const PieceType& p) { return p.is_circle; });
    const int ub_init = (orig_inst.proven_upper_bound > 0) ? orig_inst.proven_upper_bound : orig_inst.n_upper;
    const int64_t max_pls_cap = all_circles ? cfg.max_circle_placements : cfg.max_polygon_placements;
    const int64_t est_pls = std::min<int64_t>(
        max_pls_cap,
        static_cast<int64_t>(std::max(1, ub_init)) * std::max(1, orig_inst.total_pieces_per_set));
    // Dynamic reserve scales with output size so streaming write + final validation ALWAYS finish inside deadline.
    const double reserve_raw = std::clamp(1.0 + 0.000003 * static_cast<double>(est_pls), 1.2, 10.0);
    const double reserve_sec = std::min(cfg.time_limit_sec * 0.25, reserve_raw);
    const double search_budget = std::max(0.1, cfg.time_limit_sec - reserve_sec);
    const auto deadline = t_start + std::chrono::duration_cast<SteadyClock::duration>(
                                        std::chrono::duration<double>(search_budget));

    PhaseProfiler prof;
    auto elapsed = [&]() -> double {
        return std::chrono::duration<double>(SteadyClock::now() - t_start).count();
    };

    auto last_stop_check = t_start - std::chrono::seconds(1);
    bool stop_latched = false;
    auto should_stop = [&]() -> bool {
        if (stop_latched) return true;
        const auto now = SteadyClock::now();
        if (now >= deadline) {
            stop_latched = true;
            return true;
        }
        if (cfg.stop_file.empty()) return false;
        if (now - last_stop_check < std::chrono::milliseconds(15)) return false;
        last_stop_check = now;
        std::error_code ec;
        if (std::filesystem::exists(cfg.stop_file, ec)) {
            stop_latched = true;
            return true;
        }
        return false;
    };

    auto last_progress_emit = t_start;
    auto maybe_emit_progress = [&](const std::string& strategy, uint64_t evals, uint64_t imps, double wa, int bn, double util) {
        if (!cfg.telemetry) return;
        const auto now = SteadyClock::now();
        if (now - last_progress_emit < std::chrono::milliseconds(150)) return;
        last_progress_emit = now;
        emit_telemetry_json(elapsed(), bn, wa, util, orig_inst.n_upper, strategy, evals, imps, "progress");
    };

    // Guaranteed valid fallback: empty layout (n = 0, WA = L * W)
    Solution best;
    best.num_sets = 0;
    best.waste_area = orig_inst.fabric_area();
    best.utilization = 0.0;
    best.valid = true;
    best.strategy = "empty_fallback";
    PackStats stats;
    SearchDiagnostics diag;
    Solution prev_valid_best;
    auto accept = [&](const std::vector<Placement>& pls, int n, const std::string& strat) -> bool {
        const double t_now = elapsed();
        const bool ok = try_accept_incumbent(orig_inst, pls, n, strat, t_now, best, &prev_valid_best, stats, cfg, prof);
        if (ok) {
            diag.last_improve_sec = t_now;
            if (cfg.diagnostics) {
                diag.improvements.push_back({{"t", t_now}, {"n", best.num_sets}, {"util", best.utilization}, {"strategy", strat}});
            }
            if (out_backup && prev_valid_best.num_sets > 0) {
                *out_backup = prev_valid_best;
            }
        }
        return ok;
    };

    Instance inst = orig_inst;

    // Distinguish mathematical proven upper bound from practical output/RAM safety limit.
    const int64_t safe_n_cap = std::max<int64_t>(1, max_pls_cap / std::max(1, inst.total_pieces_per_set));
    const int proven_ub = (inst.proven_upper_bound > 0) ? inst.proven_upper_bound : inst.n_upper;
    const int effective_upper = static_cast<int>(std::min<int64_t>(proven_ub, safe_n_cap));

    // Instance features for adaptive strategy portfolio
    const bool has_concave = std::any_of(inst.pieces.begin(), inst.pieces.end(), [](const PieceType& p) {
        return !p.is_circle && p.concavity_ratio < 0.78;
    });

    if (inst.pieces.empty() || effective_upper <= 0) {
        best.runtime_sec = elapsed();
        if (cfg.telemetry) {
            emit_telemetry_json(best.runtime_sec, best.num_sets, best.waste_area, best.utilization,
                                orig_inst.n_upper, best.strategy, 0, 0, "done");
        }
        return best;
    }

    if (cfg.telemetry) {
        emit_telemetry_json(0.0, 0, best.waste_area, 0.0, orig_inst.n_upper, "initializing", 0, 0, "start");
    }

    // 1. Mathematically valid continuous feasibility check
    for (auto& pt : inst.pieces) {
        std::string reason;
        if (is_piece_proven_infeasible(pt, inst.L, inst.W, &reason)) {
            best.runtime_sec = elapsed();
            best.strategy = "proven_infeasible_" + reason;
            if (cfg.telemetry) {
                emit_telemetry_json(best.runtime_sec, 0, best.waste_area, 0.0, orig_inst.n_upper,
                                    best.strategy, 0, 0, "done");
            }
            return best;
        }

        bool fits_any = false;
        for (const auto& var : pt.variants) {
            if (var.width <= inst.L + 1e-9 && var.height <= inst.W + 1e-9) {
                fits_any = true;
                break;
            }
        }
        if (!fits_any) {
            double fit_ang = 0.0;
            if (find_continuous_fitting_angle(pt, inst.L, inst.W, fit_ang)) {
                RotatedVariant fv = build_rotated_variant(pt, fit_ang);
                pt.variants.insert(pt.variants.begin(), std::move(fv));
                pt.smart_angles.insert(pt.smart_angles.begin(), fit_ang);
            } else {
                best.runtime_sec = elapsed();
                best.strategy = "heuristic_no_fit_found";
                if (cfg.telemetry) {
                    emit_telemetry_json(best.runtime_sec, 0, best.waste_area, 0.0, orig_inst.n_upper,
                                        best.strategy, 0, 0, "done");
                }
                return best;
            }
        }
    }

    // 1.5 Geometry-based specialized solver dispatcher (identical circles, multi-circles, rectangles, triangles)
    if (cfg.use_specialized && !should_stop()) {
        const auto st0 = SteadyClock::now();
        PackAttemptResult sres;
        int sn = 0;
        std::string sstrat;
        if (try_specialized_solver(inst, cfg, deadline, stats, sres, sn, sstrat)) {
            prof.warm_ms += ms_since(st0);
            if (sn > 0) {
                accept(sres.placements, sn, sstrat);
            } else if (best.num_sets == 0) {
                best.strategy = sstrat;
            }
            // Early-exit audit for identical circles: exit ONLY when proven optimal,
            // certified >= 99.5% of Oler's proven bound, or resource-capped!
            if (inst.pieces.size() == 1 && inst.pieces[0].is_circle) {
                const double cert = (proven_ub > 0) ? (static_cast<double>(best.num_sets) / proven_ub) : 0.0;
                const bool capped = (best.strategy == "specialized_identical_circles_capped");
                const bool done_circle = (best.num_sets >= proven_ub && proven_ub > 0) || (cert >= 0.995) || capped ||
                                         (static_cast<int64_t>(best.num_sets) * inst.total_pieces_per_set > 2000);
                if (done_circle) {
                    best.runtime_sec = elapsed();
                    if (cfg.profile) {
                        std::cerr << "[PROFILE] motifs_ms=" << prof.motifs_ms
                                  << " warm_ms=" << prof.warm_ms
                                  << " validate_ms=" << prof.validate_ms
                                  << " proven_ub=" << proven_ub
                                  << " eff_upper=" << effective_upper << "\n";
                    }
                    if (cfg.telemetry) {
                        emit_telemetry_json(best.runtime_sec, best.num_sets, best.waste_area, best.utilization,
                                            proven_ub, best.strategy, stats.candidates_evaluated, stats.improvements,
                                            "done");
                    }
                    return best;
                }
                // Otherwise (small/medium circle container with gap > 0.5%), continue searching non-lattice arrangements!
            }
            // Early exit when mathematically proven upper bound is achieved, OR when a specialized
            // solver hit the practical RAM/output resource cap (never attempt general search over 200k+ pieces!).
            const bool spec_capped = (best.strategy.size() >= 7 &&
                                      best.strategy.compare(best.strategy.size() - 7, 7, "_capped") == 0);
            if ((best.num_sets >= proven_ub && proven_ub > 0) || spec_capped) {
                best.runtime_sec = elapsed();
                if (cfg.profile) {
                    std::cerr << "[PROFILE] motifs_ms=" << prof.motifs_ms
                              << " warm_ms=" << prof.warm_ms
                              << " validate_ms=" << prof.validate_ms
                              << " proven_ub=" << proven_ub
                              << " eff_upper=" << effective_upper << "\n";
                }
                if (cfg.telemetry) {
                    emit_telemetry_json(best.runtime_sec, best.num_sets, best.waste_area, best.utilization,
                                        proven_ub, best.strategy, stats.candidates_evaluated, stats.improvements,
                                        "done");
                }
                return best;
            }
        }
    }

    // 2. Dynamic diversified multi-angle motif banks (Strategy E: Banks 0/1/2)
    std::vector<std::vector<PairMotif>> motif_banks(3);
    if (cfg.use_pair_motifs && !should_stop()) {
        const auto mt0 = SteadyClock::now();
        const auto motif_deadline = t_start + std::chrono::duration_cast<SteadyClock::duration>(
                                                  std::chrono::duration<double>(std::min(0.65, search_budget * 0.12)));
        motif_banks = discover_diverse_motif_banks(inst, cfg.clearance, motif_deadline, 14);
        prof.motifs_ms += ms_since(mt0);
    }
    const std::vector<PairMotif>& motifs = motif_banks[0];

    // 3. Phase 0: Ultra-fast Motif-Aware MaxRects + Guillotine warm-start (< 250 ms)
    if (!should_stop()) {
        const auto wt0 = SteadyClock::now();
        int n_fit = 0;
        const auto warm_deadline = std::min(
            deadline,
            t_start + std::chrono::duration_cast<SteadyClock::duration>(
                          std::chrono::duration<double>(std::min(0.45, search_budget * 0.18))));
        auto warm = pack_fast_warm_start(inst, cfg, motifs, warm_deadline, stats, n_fit);
        prof.warm_ms += ms_since(wt0);
        if (n_fit > 0) {
            try_accept_incumbent(orig_inst, warm.placements, n_fit, "warm_maxrects_motifs",
                                 elapsed(), best, &prev_valid_best, stats, cfg, prof);
        }
        // V8: Quick non-destructive check of Bank 3 (3-4 copy spoon-stack motifs) for climbing above warm-start!
        if (motif_banks.size() >= 4 && !motif_banks[3].empty() && best.num_sets < effective_upper && !should_stop()) {
            const auto wt3 = SteadyClock::now();
            const auto b3_dl = std::min(deadline, wt3 + std::chrono::milliseconds(40));
            while (best.num_sets < effective_upper && SteadyClock::now() < b3_dl && !should_stop()) {
                auto mr3 = pack_motif_maxrects_search(inst, best.num_sets + 1, cfg, motif_banks[3],
                                                      cfg.seed ^ 0x51a7c0deULL, 12, b3_dl, stats, nullptr);
                if (mr3.complete && try_accept_incumbent(orig_inst, mr3.placements, best.num_sets + 1,
                                                         "warm_spoon_stack_motifs", elapsed(), best,
                                                         &prev_valid_best, stats, cfg, prof)) {
                    continue;
                }
                break;
            }
            prof.warm_ms += ms_since(wt3);
        }
    }

    // 4. Exact-contact fallback immediately for tight small instances (n_upper <= 8 && best == 0)
    if (best.num_sets == 0 && effective_upper >= 1 && effective_upper <= 8 && !should_stop()) {
        const auto et0 = SteadyClock::now();
        const auto ex_dl = std::min(
            deadline,
            SteadyClock::now() + std::chrono::duration_cast<SteadyClock::duration>(
                                     std::chrono::duration<double>(std::min(0.8, search_budget * 0.30))));
        auto exact = pack_exact_contact(inst, 1, ex_dl, stats, cfg.stop_file);
        prof.exact_ms += ms_since(et0);
        if (exact.complete) {
            try_accept_incumbent(orig_inst, exact.placements, 1, "exact_contact_fit",
                                 elapsed(), best, &prev_valid_best, stats, cfg, prof);
        }
    }

    // 5. V3 Chained compaction-assisted climbing right after warm_start!
    //    Profiling showed `compact_extend` yields fast +1..+4 sets before heavy binary search!
    if (best.num_sets > 0 && best.num_sets < effective_upper && cfg.use_compaction && !should_stop()) {
        int chain_steps = 0;
        while (best.num_sets < effective_upper && chain_steps < 8 && !should_stop()) {
            const auto xt0 = SteadyClock::now();
            const int target_n = best.num_sets + 1;
            const auto step_dl = std::min(
                deadline,
                SteadyClock::now() + std::chrono::duration_cast<SteadyClock::duration>(
                                         std::chrono::duration<double>(std::min(0.40, search_budget * 0.10))));
            auto inc = try_incremental_extend(inst, target_n, best.placements, cfg,
                                              cfg.seed + static_cast<uint64_t>(target_n) * 43,
                                              step_dl, stats);
            prof.extend_ms += ms_since(xt0);
            if (inc.complete && try_accept_incumbent(orig_inst, inc.placements, target_n, "compact_extend",
                                                     elapsed(), best, &prev_valid_best, stats, cfg, prof)) {
                chain_steps++;
            } else {
                break;
            }
        }
    }

    // 6. Phase 1: Bounded binary search on target n using BitsetGrid-accelerated exact nesting BLF
    //    Cap binary-search budget at 35% of remaining search budget so ALNS & restarts never starve!
    {
        const auto p1_t0 = SteadyClock::now();
        const double rem_now = std::chrono::duration<double>(deadline - p1_t0).count();
        const auto p1_dl = std::min(
            deadline,
            p1_t0 + std::chrono::duration_cast<SteadyClock::duration>(
                        std::chrono::duration<double>(rem_now * (has_concave ? 0.25 : 0.38))));
        int lo = best.num_sets;
        int hi = effective_upper;
        while (lo < hi && !should_stop() && SteadyClock::now() < p1_dl) {
            const int mid = lo + (hi - lo + 1) / 2;
            const double rem_p1 = std::chrono::duration<double>(p1_dl - SteadyClock::now()).count();
            const double trial_sec = std::clamp(rem_p1 * 0.50, 0.18, 4.0);
            const auto trial_dl = std::min(
                p1_dl,
                SteadyClock::now() + std::chrono::duration_cast<SteadyClock::duration>(
                                         std::chrono::duration<double>(trial_sec)));
            auto attempt = pack_global_constructive(inst, mid, cfg, OrderingMode::AreaDesc,
                                                    motifs, cfg.seed, trial_dl, stats, false, false);
            if (attempt.complete) {
                if (try_accept_incumbent(orig_inst, attempt.placements, mid, "bitset_blf_motifs",
                                         elapsed(), best, &prev_valid_best, stats, cfg, prof)) {
                    lo = mid;
                } else {
                    hi = mid - 1;
                }
            } else {
                if (SteadyClock::now() < trial_dl && !should_stop()) {
                    hi = mid - 1;
                } else {
                    hi = std::max(lo, mid - std::max(1, (mid - lo) / 2));
                }
            }
        }
        prof.phase1_ms += ms_since(p1_t0);
    }

    // Exact-contact fallback for target_n = best + 1 on tiny tight instances
    if (best.num_sets < effective_upper &&
        static_cast<int64_t>(inst.total_pieces_per_set) * (best.num_sets + 1) <= 16 &&
        !should_stop()) {
        const auto et0 = SteadyClock::now();
        const auto ex_dl = std::min(
            deadline,
            SteadyClock::now() + std::chrono::duration_cast<SteadyClock::duration>(
                                     std::chrono::duration<double>(0.5)));
        auto exact = pack_exact_contact(inst, best.num_sets + 1, ex_dl, stats, cfg.stop_file);
        prof.exact_ms += ms_since(et0);
        if (exact.complete) {
            try_accept_incumbent(orig_inst, exact.placements, best.num_sets + 1, "exact_contact_fit",
                                 elapsed(), best, &prev_valid_best, stats, cfg, prof);
        }
    }

    maybe_emit_progress("phase1_complete", stats.candidates_evaluated, stats.improvements,
                        best.waste_area, best.num_sets, best.utilization);

    // 7. Phase 2: Adaptive strategy portfolio with diverse top-3 partial pool!
    const std::vector<OrderingMode> base_orderings = has_concave
        ? std::vector<OrderingMode>{
              OrderingMode::ConcavityThenArea,
              OrderingMode::AreaDesc,
              OrderingMode::MaxDimDesc,
              OrderingMode::BBoxAreaDesc,
              OrderingMode::WidthDesc,
              OrderingMode::PerimeterDesc,
          }
        : std::vector<OrderingMode>{
              OrderingMode::AreaDesc,
              OrderingMode::MaxDimDesc,
              OrderingMode::BBoxAreaDesc,
              OrderingMode::ConcavityThenArea,
              OrderingMode::WidthDesc,
              OrderingMode::PerimeterDesc,
          };

    int attempt_idx = 0;
    int last_target_n = -1;
    int stagnation_iters = 0;
    bool tried_inc_extend = false;
    bool tried_strip_pack = false;
    std::vector<PackAttemptResult> partial_pool;
    partial_pool.reserve(4);

    auto add_to_pool = [&](const PackAttemptResult& p) {
        if (p.placed_count <= 0) return;
        if (partial_pool.size() < 3) {
            partial_pool.push_back(p);
        } else {
            size_t worst_i = 0;
            for (size_t i = 1; i < partial_pool.size(); ++i) {
                if (partial_pool[i].unplaced_area > partial_pool[worst_i].unplaced_area) worst_i = i;
            }
            if (p.unplaced_area < partial_pool[worst_i].unplaced_area) {
                partial_pool[worst_i] = p;
            }
        }
    };

    // Resolve parallel worker count:
    //   0 = adaptive auto (1t for short <=2.5s budgets to eliminate contention/fragmentation,
    //                      4t for >2.5s budgets so Worker 2 fine_mode & NFP always participate!)
    //   1 = deterministic single-threaded
    int n_threads = cfg.num_threads;
    if (n_threads <= 0) {
        const unsigned hw = std::thread::hardware_concurrency();
        const int hw_cap = std::clamp(static_cast<int>(hw / 2), 1, 4);
        n_threads = (cfg.time_limit_sec <= 2.5) ? 1 : hw_cap;
    }
    n_threads = std::clamp(n_threads, 1, 8);

    const double rem_before_p2 = std::chrono::duration<double>(deadline - SteadyClock::now()).count();
    if (n_threads >= 2 && best.num_sets < effective_upper && !should_stop() && rem_before_p2 >= 0.45 &&
        static_cast<int64_t>(best.num_sets + 1) * inst.total_pieces_per_set <= 2500) {
        std::atomic<int> shared_best_n{best.num_sets};
        std::atomic<bool> stop_flag{false};
        std::mutex incumbent_mtx;
        std::atomic<uint64_t> shared_evals{stats.candidates_evaluated};
        std::atomic<double> shared_last_imp_sec{diag.last_improve_sec};
        std::atomic<uint64_t> shared_stag_restarts{0};

        auto worker_fn = [&](int wid) {
            PackStats wstats;
            PhaseProfiler wprof;
            SteadyClock::time_point w_last_stop = t_start - std::chrono::seconds(1);
            auto w_should_stop = [&]() -> bool {
                if (stop_flag.load(std::memory_order_relaxed)) return true;
                const auto now = SteadyClock::now();
                if (now >= deadline) {
                    stop_flag.store(true, std::memory_order_relaxed);
                    return true;
                }
                if (cfg.stop_file.empty()) return false;
                if (now - w_last_stop < std::chrono::milliseconds(15)) return false;
                w_last_stop = now;
                std::error_code ec;
                if (std::filesystem::exists(cfg.stop_file, ec)) {
                    stop_flag.store(true, std::memory_order_relaxed);
                    return true;
                }
                return false;
            };

            auto w_accept = [&](const std::vector<Placement>& pls, int n, const std::string& strat) -> bool {
                if (n <= shared_best_n.load(std::memory_order_relaxed)) return false;
                std::lock_guard<std::mutex> lk(incumbent_mtx);
                if (n <= best.num_sets) return false;
                stats.candidates_evaluated = shared_evals.load(std::memory_order_relaxed) + wstats.candidates_evaluated;
                const double t_now = elapsed();
                const bool ok = try_accept_incumbent(orig_inst, pls, n, strat, t_now, best,
                                                     &prev_valid_best, stats, cfg, wprof);
                if (ok) {
                    diag.last_improve_sec = t_now;
                    shared_last_imp_sec.store(t_now, std::memory_order_relaxed);
                    if (cfg.diagnostics) {
                        diag.improvements.push_back({{"t", t_now}, {"n", best.num_sets}, {"util", best.utilization}, {"strategy", strat}});
                    }
                    shared_best_n.store(best.num_sets, std::memory_order_relaxed);
                    if (out_backup && prev_valid_best.num_sets > 0) *out_backup = prev_valid_best;
                    if (best.num_sets >= effective_upper) stop_flag.store(true, std::memory_order_relaxed);
                }
                return ok;
            };

            const uint64_t w_base_seed = cfg.seed + static_cast<uint64_t>(wid + 1) * 0x9e3779b97f4a7c15ULL;
            int w_iter = 0;
            int w_last_target = -1;
            uint64_t w_n1_attempts = 0, w_overlap_attempts = 0;
            uint64_t w_layouts = 0, w_unique = 0, w_dups = 0;
            std::unordered_set<uint64_t> w_sigs;
            std::vector<PackAttemptResult> w_pool;
            auto w_add_pool = [&](const PackAttemptResult& p) {
                if (p.placed_count <= 0) return;
                w_layouts++;
                const uint64_t sig = compute_layout_signature(inst, p.placements);
                if (w_sigs.insert(sig).second) {
                    w_unique++;
                } else {
                    w_dups++;
                    return; // Deduplicate identical partial layouts!
                }
                if (w_pool.size() < 4) {
                    w_pool.push_back(p);
                } else {
                    size_t wi = 0;
                    for (size_t i = 1; i < w_pool.size(); ++i) {
                        if (w_pool[i].unplaced_area > w_pool[wi].unplaced_area) wi = i;
                    }
                    if (p.unplaced_area < w_pool[wi].unplaced_area) w_pool[wi] = p;
                }
            };

            const int role = wid % 4;
            while (!w_should_stop() && shared_best_n.load(std::memory_order_relaxed) < effective_upper) {
                const int target_n = shared_best_n.load(std::memory_order_relaxed) + 1;
                if (target_n != w_last_target) {
                    w_last_target = target_n;
                    w_iter = 0;
                    w_pool.clear();
                }
                w_n1_attempts++;
                const uint64_t rseed = w_base_seed + static_cast<uint64_t>(w_iter) * 2654435761ULL;
                const auto now = SteadyClock::now();
                const double w_rem_sec = std::chrono::duration<double>(deadline - now).count();
                int eff_slice_ms = cfg.slice_ms;
                if (eff_slice_ms <= 0) {
                    // Adaptive slice scheduling: base 1800ms, expand when stagnant & plenty of budget remains
                    eff_slice_ms = (w_iter >= 6 && w_rem_sec > 10.0) ? 3500 : 1800;
                }
                const auto slice_dl = std::min(deadline, now + std::chrono::milliseconds(eff_slice_ms));
                const int bank_idx = w_iter % static_cast<int>(std::max<size_t>(1, motif_banks.size()));
                const auto& w_motifs = (!motif_banks[bank_idx].empty()) ? motif_banks[bank_idx] : motifs;
                const double t_el = std::chrono::duration<double>(now - t_start).count();
                const double stag_sec = std::max(0.0, t_el - shared_last_imp_sec.load(std::memory_order_relaxed));
                const int time_stag = (stag_sec > 65.0) ? 4 : (stag_sec > 40.0) ? 3 : (stag_sec > 20.0) ? 2 : (stag_sec > 8.0) ? 1 : 0;
                const int stag_lvl = std::max(std::min(4, w_iter / 3), time_stag);
                if (time_stag > 0 && (w_iter % 4 == 0)) {
                    shared_stag_restarts.fetch_add(1, std::memory_order_relaxed);
                }

                if (role == 0) {
                    // Specialist 0: Alternating Strip-Compact, V7 Large-First Cavity Fill & Overlap Minimization (GLS)!
                    if (cfg.use_cavity_fill && w_iter % 3 == 2) {
                        const auto ct0 = SteadyClock::now();
                        auto cf = pack_large_first_cavity_fill(inst, target_n, cfg, w_motifs, rseed, slice_dl, wstats);
                        wprof.extend_ms += ms_since(ct0);
                        if (cf.complete) {
                            w_accept(cf.placements, target_n, "large_first_cavity_fill");
                        } else if (cf.placed_count > 0 && cfg.use_alns && !w_should_stop() &&
                                   cf.total_required - cf.placed_count <= std::max(24, inst.total_pieces_per_set)) {
                            const auto at0 = SteadyClock::now();
                            auto al = alns_repair(inst, target_n, cf, cfg, rseed ^ 0x9e3779b9ULL, slice_dl, wstats, stag_lvl);
                            wprof.alns_ms += ms_since(at0);
                            if (al.complete) w_accept(al.placements, target_n, "large_first_cavity+alns");
                            else w_add_pool(al);
                        }
                    } else if (cfg.use_overlap_min && (w_iter % 3 == 1 || !cfg.use_strip_pack)) {
                        std::vector<Placement> cur_best_pls;
                        {
                            std::lock_guard<std::mutex> lk(incumbent_mtx);
                            cur_best_pls = best.placements;
                        }
                        w_overlap_attempts++;
                        const auto ot0 = SteadyClock::now();
                        auto ov = pack_overlap_minimize_n1(inst, target_n, cur_best_pls, w_motifs, cfg, rseed, slice_dl, wstats, w_iter % 3, deadline);
                        wprof.overlap_ms += ms_since(ot0);
                        if (ov.complete) {
                            w_accept(ov.placements, target_n, "overlap_min_gls");
                        }
                    } else if (cfg.use_strip_pack) {
                        const auto st0 = SteadyClock::now();
                        auto sp = pack_strip_compact_search(inst, target_n, cfg, w_motifs, rseed, slice_dl, wstats);
                        wprof.extend_ms += ms_since(st0);
                        if (sp.complete) {
                            w_accept(sp.placements, target_n, "strip_compact");
                        } else if (sp.placed_count > 0 && !w_should_stop()) {
                            const auto rt0 = SteadyClock::now();
                            auto rep = repair_partial_with_compaction(inst, target_n, sp, cfg, rseed ^ 0x517cc1b7ULL, slice_dl, wstats);
                            wprof.extend_ms += ms_since(rt0);
                            if (rep.complete) {
                                w_accept(rep.placements, target_n, "strip_compact+repair");
                            } else if (cfg.use_alns && rep.placed_count > 0 && !w_should_stop()) {
                                const auto at0 = SteadyClock::now();
                                auto al = alns_repair(inst, target_n, rep, cfg, rseed ^ 0x2545f491ULL, slice_dl, wstats, stag_lvl);
                                wprof.alns_ms += ms_since(at0);
                                if (al.complete) w_accept(al.placements, target_n, "strip_compact+alns");
                                else w_add_pool(al);
                            }
                        }
                    }
                } else if (role == 1 && !w_motifs.empty()) {
                    // Specialist 1: Deep Diversified Multi-Bank Motif-Aware MaxRects + Stagnation Motif Perturbation
                    std::vector<PairMotif> pert_motifs;
                    const std::vector<PairMotif>* w_mptr = &w_motifs;
                    if (time_stag >= 1 && w_motifs.size() > 1) {
                        std::mt19937_64 mrng(rseed ^ 0xd1b54a32d192ed03ULL);
                        const bool only_pairs = (w_iter % 3 == 1);
                        for (const auto& m : w_motifs) {
                            if (only_pairs && !m.extras.empty()) continue;
                            if ((mrng() % 100) >= 35) pert_motifs.push_back(m);
                        }
                        if (!pert_motifs.empty()) w_mptr = &pert_motifs;
                    }
                    const auto mt0 = SteadyClock::now();
                    PackAttemptResult m_part;
                    auto mr = pack_motif_maxrects_search(inst, target_n, cfg, *w_mptr, rseed, 48, slice_dl, wstats, &m_part);
                    wprof.warm_ms += ms_since(mt0);
                    if (mr.complete) {
                        w_accept(mr.placements, target_n, (bank_idx == 1) ? "motif_interlock_maxrects" : "motif_maxrects_search");
                    } else if (m_part.placed_count > 0 && !w_should_stop() &&
                               m_part.total_required - m_part.placed_count <= std::max(28, inst.total_pieces_per_set)) {
                        const auto rt0 = SteadyClock::now();
                        auto rep = repair_partial_with_compaction(inst, target_n, m_part, cfg, rseed ^ 0xa5a5a5a5ULL, slice_dl, wstats);
                        wprof.extend_ms += ms_since(rt0);
                        if (rep.complete) {
                            w_accept(rep.placements, target_n, "motif_maxrects+repair");
                        } else if (cfg.use_alns && rep.placed_count > 0 && !w_should_stop()) {
                            const auto at0 = SteadyClock::now();
                            auto al = alns_repair(inst, target_n, rep, cfg, rseed ^ 0x3c6ef372ULL, slice_dl, wstats, stag_lvl);
                            wprof.alns_ms += ms_since(at0);
                            if (al.complete) w_accept(al.placements, target_n, "motif_maxrects+alns");
                            else w_add_pool(al);
                        }
                    }
                } else if (role == 3 && cfg.use_compaction) {
                    // Specialist 3: V8 Targeted n+1 Bottleneck Reconstruction (primary!) + Incremental Extend + Overlap Min
                    std::vector<Placement> cur_best_pls;
                    int cur_best_n = 0;
                    {
                        std::lock_guard<std::mutex> lk(incumbent_mtx);
                        cur_best_pls = best.placements;
                        cur_best_n = best.num_sets;
                    }
                    if (cur_best_n > 0 && cur_best_n + 1 == target_n && !cur_best_pls.empty() && (w_iter % 3 != 2)) {
                        const auto xt0 = SteadyClock::now();
                        auto nr = pack_localized_n1_reconstruct(inst, target_n, cur_best_pls, cfg, rseed, slice_dl, wstats, stag_lvl);
                        wprof.extend_ms += ms_since(xt0);
                        if (nr.complete) {
                            w_accept(nr.placements, target_n, "localized_n1_reconstruct");
                        } else if (nr.placed_count > 0) {
                            w_add_pool(nr);
                            if (cfg.use_alns && !w_should_stop() && nr.total_required - nr.placed_count <= std::max(28, inst.total_pieces_per_set)) {
                                const auto at0 = SteadyClock::now();
                                auto al = alns_repair(inst, target_n, nr, cfg, rseed ^ 0x7f4a7c15ULL, slice_dl, wstats, stag_lvl);
                                wprof.alns_ms += ms_since(at0);
                                if (al.complete) w_accept(al.placements, target_n, "localized_n1+alns");
                                else w_add_pool(al);
                            }
                        }
                    } else if (cfg.use_overlap_min && cur_best_n > 0 && cur_best_n + 1 == target_n) {
                        w_overlap_attempts++;
                        const auto ot0 = SteadyClock::now();
                        auto ov = pack_overlap_minimize_n1(inst, target_n, cur_best_pls, w_motifs, cfg, rseed, slice_dl, wstats, 1, deadline);
                        wprof.overlap_ms += ms_since(ot0);
                        if (ov.complete) w_accept(ov.placements, target_n, "overlap_min_incumbent");
                    } else if (cur_best_n > 0 && cur_best_n + 1 == target_n && !cur_best_pls.empty()) {
                        const auto xt0 = SteadyClock::now();
                        auto inc = try_incremental_extend(inst, target_n, cur_best_pls, cfg, rseed, slice_dl, wstats);
                        wprof.extend_ms += ms_since(xt0);
                        if (inc.complete) {
                            w_accept(inc.placements, target_n, "compact_extend");
                        } else if (inc.placed_count > 0 && cfg.use_alns && !w_should_stop()) {
                            const auto at0 = SteadyClock::now();
                            auto al = alns_repair(inst, target_n, inc, cfg, rseed ^ 0x7f4a7c15ULL, slice_dl, wstats, stag_lvl);
                            wprof.alns_ms += ms_since(at0);
                            if (al.complete) w_accept(al.placements, target_n, "compact_extend+alns");
                            else w_add_pool(al);
                        }
                    } else {
                        const OrderingMode ord = base_orderings[w_iter % base_orderings.size()];
                        const auto ct0 = SteadyClock::now();
                        auto cr = pack_global_constructive(inst, target_n, cfg, ord, w_motifs, rseed, slice_dl, wstats,
                                                           (w_iter % 2 == 1), (w_iter % 3 == 0));
                        wprof.constructive_ms += ms_since(ct0);
                        if (cr.complete) w_accept(cr.placements, target_n, "parallel_constructive");
                        else if (cr.placed_count > 0) w_add_pool(cr);
                    }
                } else {
                    // Specialist 2 (and fallback): Minkowski NFP boundary-intersection + fine BitsetGrid BLF/Best-Fit/Strip
                    if (cfg.use_nfp && w_iter >= 6 && w_iter % 5 == 4 && !w_should_stop()) {
                        const OrderingMode nord = base_orderings[w_iter % base_orderings.size()];
                        const auto nt0 = SteadyClock::now();
                        auto nf = pack_nfp_contact_search(inst, target_n, cfg, nord, rseed, slice_dl, wstats);
                        wprof.constructive_ms += ms_since(nt0);
                        if (nf.complete) {
                            w_accept(nf.placements, target_n, "nfp_minkowski_contact");
                        } else if (nf.placed_count > 0) {
                            w_add_pool(nf);
                            if (cfg.use_alns && nf.total_required - nf.placed_count <= std::max(24, inst.total_pieces_per_set) && !w_should_stop()) {
                                const auto at0 = SteadyClock::now();
                                const auto al_dl = std::min(slice_dl, SteadyClock::now() + std::chrono::milliseconds(cfg.alns_slice_ms));
                                auto al = alns_repair(inst, target_n, nf, cfg, rseed ^ 0x517cc1b7ULL, al_dl, wstats, stag_lvl);
                                wprof.alns_ms += ms_since(at0);
                                if (al.complete) w_accept(al.placements, target_n, "nfp_minkowski+alns");
                                else w_add_pool(al);
                            }
                        }
                        w_iter++;
                        continue;
                    }
                    const bool det = (w_iter < static_cast<int>(base_orderings.size() * 3));
                    const OrderingMode ord = det ? base_orderings[w_iter % base_orderings.size()] : OrderingMode::RandomWeighted;
                    const int band = det ? (w_iter / static_cast<int>(base_orderings.size())) : (w_iter % 3);
                    const bool bf = (band == 1);
                    const bool rm = (band == 2);
                    const bool fine = (w_iter >= 2) && ((w_iter % 2 == 0) || (w_iter < 10));
                    const std::string sname = det
                                                  ? ((fine ? "fine_" : "") + std::string(rm ? "strip_" : (bf ? "bestfit_" : "blf_")) + std::to_string(w_iter % base_orderings.size()))
                                                  : (fine ? "fine_random_greedy" : "random_greedy");
                    const auto ct0 = SteadyClock::now();
                    auto cr = pack_global_constructive(inst, target_n, cfg, ord, w_motifs, rseed, slice_dl, wstats, bf, rm, fine);
                    wprof.constructive_ms += ms_since(ct0);
                    if (cr.complete) {
                        w_accept(cr.placements, target_n, sname);
                    } else if (cr.placed_count > 0) {
                        w_add_pool(cr);
                        if (cfg.use_alns && !w_should_stop()) {
                            const auto& sp = (w_iter % 2 == 0 || w_pool.empty()) ? cr : w_pool[w_iter % w_pool.size()];
                            if (sp.placed_count > 0 && sp.total_required - sp.placed_count <= std::max(24, inst.total_pieces_per_set)) {
                                const auto at0 = SteadyClock::now();
                                const auto al_dl = std::min(slice_dl, SteadyClock::now() + std::chrono::milliseconds(cfg.alns_slice_ms));
                                auto al = alns_repair(inst, target_n, sp, cfg, rseed ^ 0x9e3779b9ULL, al_dl, wstats, stag_lvl);
                                wprof.alns_ms += ms_since(at0);
                                if (al.complete) w_accept(al.placements, target_n, sname + "+alns");
                                else w_add_pool(al);
                            }
                        }
                    }
                }
                w_iter++;
            }

            std::lock_guard<std::mutex> lk(incumbent_mtx);
            shared_evals.fetch_add(wstats.candidates_evaluated, std::memory_order_relaxed);
            stats.nfp_calls += wstats.nfp_calls;
            stats.nfp_cands_gen += wstats.nfp_cands_gen;
            stats.nfp_cands_acc += wstats.nfp_cands_acc;
            stats.nfp_improvements += wstats.nfp_improvements;
            stats.nfp_failed_insertions += wstats.nfp_failed_insertions;
            stats.nfp_ms += wstats.nfp_ms;
            stats.n1_reconstruct_calls += wstats.n1_reconstruct_calls;
            stats.n1_reconstruct_wins += wstats.n1_reconstruct_wins;
            stats.stagnation_restarts = shared_stag_restarts.load(std::memory_order_relaxed);
            diag.n1_attempts += w_n1_attempts;
            diag.overlap_attempts += w_overlap_attempts;
            diag.layouts_seen += w_layouts;
            diag.unique_layouts += w_unique;
            diag.duplicate_layouts += w_dups;
            prof.warm_ms += wprof.warm_ms;
            prof.extend_ms += wprof.extend_ms;
            prof.overlap_ms += wprof.overlap_ms;
            prof.constructive_ms += wprof.constructive_ms;
            prof.alns_ms += wprof.alns_ms;
            prof.validate_ms += wprof.validate_ms;
            prof.checkpoint_ms += wprof.checkpoint_ms;
        };

        std::vector<std::thread> workers;
        workers.reserve(static_cast<size_t>(n_threads));
        for (int w = 0; w < n_threads; ++w) {
            workers.emplace_back(worker_fn, w);
        }
        // Lightweight coordinator loop: enforces stop_file/deadline promptly and emits telemetry progress
        while (!stop_flag.load(std::memory_order_relaxed)) {
            if (should_stop() || shared_best_n.load(std::memory_order_relaxed) >= effective_upper) {
                stop_flag.store(true, std::memory_order_relaxed);
                break;
            }
            if (cfg.telemetry) {
                std::lock_guard<std::mutex> lk(incumbent_mtx);
                maybe_emit_progress("parallel_portfolio", shared_evals.load(std::memory_order_relaxed),
                                    stats.improvements, best.waste_area, best.num_sets, best.utilization);
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(15));
        }
        for (auto& th : workers) {
            if (th.joinable()) th.join();
        }
        stats.candidates_evaluated = shared_evals.load(std::memory_order_relaxed);
    } else {
    while (best.num_sets < effective_upper && !should_stop()) {
        const int target_n = best.num_sets + 1;
        if (target_n != last_target_n) {
            last_target_n = target_n;
            attempt_idx = 0;
            stagnation_iters = 0;
            tried_inc_extend = false;
            tried_strip_pack = false;
            partial_pool.clear();
        }
        diag.n1_attempts++;

        bool improved = false;
        const int bank_idx = attempt_idx % static_cast<int>(std::max<size_t>(1, motif_banks.size()));
        const auto& cur_motifs = (!motif_banks[bank_idx].empty()) ? motif_banks[bank_idx] : motifs;
        const int stag_lvl = std::min(4, stagnation_iters / 2);

        // V8 Localized n+1 Bottleneck Reconstruction in single-threaded mode
        if (cfg.use_compaction && best.num_sets > 0 && !should_stop() && (attempt_idx == 1 || (attempt_idx > 4 && attempt_idx % 3 == 1))) {
            const auto xt0 = SteadyClock::now();
            const double rem_now = std::chrono::duration<double>(deadline - xt0).count();
            const auto nr_dl = std::min(deadline, xt0 + std::chrono::duration_cast<SteadyClock::duration>(
                                                            std::chrono::duration<double>(std::min(0.6, rem_now * 0.25))));
            auto nr = pack_localized_n1_reconstruct(inst, target_n, best.placements, cfg,
                                                    cfg.seed + static_cast<uint64_t>(attempt_idx) * 40961ULL,
                                                    nr_dl, stats, stag_lvl);
            prof.extend_ms += ms_since(xt0);
            if (nr.complete) {
                improved = try_accept_incumbent(orig_inst, nr.placements, target_n, "localized_n1_reconstruct",
                                                elapsed(), best, &prev_valid_best, stats, cfg, prof);
                if (improved) continue;
            } else if (nr.placed_count > 0) {
                add_to_pool(nr);
            }
        }

        // V7 Large-First Exact Strip-Compact + Real-Cavity Fill in single-threaded mode
        if (cfg.use_cavity_fill && !should_stop() && (attempt_idx == 1 || (attempt_idx > 4 && attempt_idx % 5 == 4))) {
            const auto ct0 = SteadyClock::now();
            const double rem_now = std::chrono::duration<double>(deadline - ct0).count();
            const auto cf_dl = std::min(deadline, ct0 + std::chrono::duration_cast<SteadyClock::duration>(
                                                            std::chrono::duration<double>(std::min(1.2, rem_now * 0.25))));
            auto cf = pack_large_first_cavity_fill(inst, target_n, cfg, cur_motifs,
                                                   cfg.seed + static_cast<uint64_t>(attempt_idx) * 20483ULL,
                                                   cf_dl, stats);
            prof.extend_ms += ms_since(ct0);
            if (cf.complete) {
                improved = try_accept_incumbent(orig_inst, cf.placements, target_n, "large_first_cavity_fill",
                                                elapsed(), best, &prev_valid_best, stats, cfg, prof);
                if (improved) continue;
            } else if (cf.placed_count > 0) {
                add_to_pool(cf);
            }
        }

        // V7 Concavity-Aware Localized Minkowski NFP integrated directly in single-threaded mode!
        if (cfg.use_nfp && !should_stop() && (attempt_idx == 2 || (attempt_idx > 4 && attempt_idx % 4 == 2))) {
            const auto nt0 = SteadyClock::now();
            const double rem_now = std::chrono::duration<double>(deadline - nt0).count();
            const auto nf_dl = std::min(deadline, nt0 + std::chrono::duration_cast<SteadyClock::duration>(
                                                            std::chrono::duration<double>(std::min(1.2, rem_now * 0.22))));
            const OrderingMode nord = base_orderings[attempt_idx % base_orderings.size()];
            auto nf = pack_nfp_contact_search(inst, target_n, cfg, nord,
                                              cfg.seed + static_cast<uint64_t>(attempt_idx) * 65537ULL,
                                              nf_dl, stats);
            prof.constructive_ms += ms_since(nt0);
            if (nf.complete) {
                improved = try_accept_incumbent(orig_inst, nf.placements, target_n, "nfp_concave_contact",
                                                elapsed(), best, &prev_valid_best, stats, cfg, prof);
                if (improved) continue;
            } else if (nf.placed_count > 0) {
                add_to_pool(nf);
            }
        }

        // V5/V6 Continuous Overlap Minimization (GLS) in single-threaded mode (runs periodically on target_n!)
        if (cfg.use_overlap_min && !should_stop() && (attempt_idx == 1 || (attempt_idx > 4 && attempt_idx % 3 == 0))) {
            diag.overlap_attempts++;
            const auto ot0 = SteadyClock::now();
            const double rem_now = std::chrono::duration<double>(deadline - ot0).count();
            const auto ov_dl = std::min(deadline, ot0 + std::chrono::duration_cast<SteadyClock::duration>(
                                                            std::chrono::duration<double>(std::min(2.0, rem_now * 0.35))));
            auto ov = pack_overlap_minimize_n1(inst, target_n, best.placements, cur_motifs, cfg,
                                               cfg.seed + static_cast<uint64_t>(attempt_idx) * 100003ULL,
                                               ov_dl, stats, attempt_idx % 3);
            prof.overlap_ms += ms_since(ot0);
            if (ov.complete) {
                improved = try_accept_incumbent(orig_inst, ov.placements, target_n, "overlap_min_gls",
                                                elapsed(), best, &prev_valid_best, stats, cfg, prof);
                if (improved) continue;
            }
        }

        // Fast compact Multi-Start Motif-Aware MaxRects Burst + Partial Recovery
        if (!motifs.empty() && attempt_idx == 0 && !tried_inc_extend && !should_stop()) {
            const auto mt0 = SteadyClock::now();
            const double rem_now = std::chrono::duration<double>(deadline - mt0).count();
            const auto burst_dl = std::min(
                deadline,
                mt0 + std::chrono::duration_cast<SteadyClock::duration>(
                          std::chrono::duration<double>(std::min(0.35, rem_now * 0.10))));
            PackAttemptResult m_partial;
            auto mres = pack_motif_maxrects_search(inst, target_n, cfg, motifs,
                                                   cfg.seed + static_cast<uint64_t>(target_n) * 7919ULL,
                                                   24, burst_dl, stats, &m_partial);
            prof.warm_ms += ms_since(mt0);
            if (mres.complete) {
                improved = try_accept_incumbent(orig_inst, mres.placements, target_n, "motif_maxrects_search",
                                                elapsed(), best, &prev_valid_best, stats, cfg, prof);
                if (improved) continue;
            } else if (m_partial.placed_count > 0) {
                add_to_pool(m_partial);
            }
        }

        // V4 Strip-Packing Transformation (L_relaxed x W -> exact polygon compaction into L x W + cavity repair!)
        if (cfg.use_strip_pack && !tried_strip_pack && !should_stop()) {
            tried_strip_pack = true;
            const auto sp_t0 = SteadyClock::now();
            const double rem_now = std::chrono::duration<double>(deadline - sp_t0).count();
            const auto sp_dl = std::min(
                deadline,
                sp_t0 + std::chrono::duration_cast<SteadyClock::duration>(
                            std::chrono::duration<double>(std::min(1.6, rem_now * 0.28))));
            auto sp = pack_strip_compact_search(inst, target_n, cfg, motifs,
                                                cfg.seed + static_cast<uint64_t>(target_n) * 104729ULL,
                                                sp_dl, stats);
            prof.extend_ms += ms_since(sp_t0);
            if (sp.complete) {
                improved = try_accept_incumbent(orig_inst, sp.placements, target_n, "strip_compact",
                                                elapsed(), best, &prev_valid_best, stats, cfg, prof);
                if (improved) continue;
            } else if (sp.placed_count > 0 && !should_stop()) {
                const auto rp_t0 = SteadyClock::now();
                const auto rp_dl = std::min(
                    deadline,
                    rp_t0 + std::chrono::duration_cast<SteadyClock::duration>(
                                std::chrono::duration<double>(std::min(0.8, rem_now * 0.14))));
                auto rep = repair_partial_with_compaction(inst, target_n, sp, cfg,
                                                          cfg.seed + static_cast<uint64_t>(target_n) * 31337ULL,
                                                          rp_dl, stats);
                prof.extend_ms += ms_since(rp_t0);
                if (rep.complete) {
                    improved = try_accept_incumbent(orig_inst, rep.placements, target_n, "strip_compact+repair",
                                                    elapsed(), best, &prev_valid_best, stats, cfg, prof);
                    if (improved) continue;
                } else {
                    add_to_pool(rep.placed_count > 0 ? rep : sp);
                }
            }
        }

        if (!tried_inc_extend && best.num_sets > 0 && cfg.use_compaction) {
            tried_inc_extend = true;
            const auto xt0 = SteadyClock::now();
            auto inc = try_incremental_extend(inst, target_n, best.placements, cfg,
                                              cfg.seed + static_cast<uint64_t>(target_n) * 31,
                                              deadline, stats);
            prof.extend_ms += ms_since(xt0);
            if (inc.complete) {
                improved = try_accept_incumbent(orig_inst, inc.placements, target_n, "compact_extend",
                                                elapsed(), best, &prev_valid_best, stats, cfg, prof);
            } else if (inc.placed_count > 0) {
                add_to_pool(inc);
                if (cfg.use_alns && inc.total_required - inc.placed_count <= std::max(18, inst.total_pieces_per_set)) {
                    const auto at0 = SteadyClock::now();
                    auto rep = alns_repair(inst, target_n, inc, cfg,
                                           cfg.seed + static_cast<uint64_t>(target_n) * 773,
                                           deadline, stats);
                    prof.alns_ms += ms_since(at0);
                    if (rep.complete) {
                        improved = try_accept_incumbent(orig_inst, rep.placements, target_n, "compact_extend+alns",
                                                        elapsed(), best, &prev_valid_best, stats, cfg, prof);
                    } else {
                        add_to_pool(rep);
                    }
                }
            }
            if (improved) continue;
        }

        if (attempt_idx < static_cast<int>(base_orderings.size() * 3)) {
            const OrderingMode ord = base_orderings[attempt_idx % base_orderings.size()];
            const int mode_band = attempt_idx / static_cast<int>(base_orderings.size());
            const bool bf = (mode_band == 1);
            const bool row_major = (mode_band == 2);
            const std::string sname = (row_major ? "strip_" : (bf ? "bestfit_" : "blf_")) +
                                      std::to_string(attempt_idx % base_orderings.size());

            const auto ct0 = SteadyClock::now();
            auto res = pack_global_constructive(inst, target_n, cfg, ord, motifs,
                                                cfg.seed + static_cast<uint64_t>(attempt_idx) * 131,
                                                deadline, stats, bf, row_major);
            prof.constructive_ms += ms_since(ct0);

            if (res.complete) {
                improved = try_accept_incumbent(orig_inst, res.placements, target_n, sname,
                                                elapsed(), best, &prev_valid_best, stats, cfg, prof);
            } else if (res.placed_count > 0) {
                add_to_pool(res);
                if (cfg.use_alns &&
                    res.total_required - res.placed_count <= std::max(16, inst.total_pieces_per_set)) {
                    const auto at0 = SteadyClock::now();
                    auto rep = alns_repair(inst, target_n, res, cfg,
                                           cfg.seed + static_cast<uint64_t>(attempt_idx) * 997,
                                           deadline, stats);
                    prof.alns_ms += ms_since(at0);
                    if (rep.complete) {
                        improved = try_accept_incumbent(orig_inst, rep.placements, target_n, sname + "+alns",
                                                        elapsed(), best, &prev_valid_best, stats, cfg, prof);
                    } else {
                        add_to_pool(rep);
                    }
                }
            }
            attempt_idx++;
            if (improved) continue;
            if (attempt_idx == static_cast<int>(base_orderings.size() * 3) && !cfg.use_alns) {
                break;
            }
        } else {
            const uint64_t rseed = cfg.seed + static_cast<uint64_t>(attempt_idx) * 2654435761ULL;
            const bool bf = (attempt_idx % 2 == 1);
            const bool row_major = (attempt_idx % 3 == 0);

            const auto ct0 = SteadyClock::now();
            const bool fine = (stagnation_iters >= 1) && (attempt_idx % 2 == 0);
            auto res = pack_global_constructive(inst, target_n, cfg, OrderingMode::RandomWeighted, cur_motifs,
                                                rseed, deadline, stats, bf, row_major, fine);
            prof.constructive_ms += ms_since(ct0);

            if (res.complete) {
                improved = try_accept_incumbent(orig_inst, res.placements, target_n, "random_greedy",
                                                elapsed(), best, &prev_valid_best, stats, cfg, prof);
            } else {
                // Alternate between repairing the FRESH diverse restart and rotating through the partial pool!
                if (cfg.use_alns && !should_stop()) {
                    const auto& seed_partial =
                        (attempt_idx % 2 == 0 && res.placed_count > 0)
                            ? res
                            : (!partial_pool.empty() ? partial_pool[attempt_idx % partial_pool.size()] : res);
                    if (seed_partial.placed_count > 0) {
                        const auto at0 = SteadyClock::now();
                        auto rep = alns_repair(inst, target_n, seed_partial, cfg,
                                               rseed ^ 0x9e3779b97f4a7c15ULL, deadline, stats, stag_lvl);
                        prof.alns_ms += ms_since(at0);
                        if (rep.complete) {
                            improved = try_accept_incumbent(orig_inst, rep.placements, target_n, "alns_repair",
                                                            elapsed(), best, &prev_valid_best, stats, cfg, prof);
                        } else {
                            diag.record_layout(inst, rep.placements);
                            add_to_pool(rep);
                        }
                    }
                }
                diag.record_layout(inst, res.placements);
                add_to_pool(res);
            }
            attempt_idx++;
            stagnation_iters++;

            if (best.num_sets == 0 && static_cast<int64_t>(inst.total_pieces_per_set) * target_n <= 8 && stagnation_iters >= 10) {
                break;
            }
            maybe_emit_progress("multi_start_alns", stats.candidates_evaluated, stats.improvements,
                                best.waste_area, best.num_sets, best.utilization);
        }

        if (!cfg.use_alns && attempt_idx >= static_cast<int>(base_orderings.size() * 3) + 8) {
            break;
        }
    }
    } // end single-threaded Phase 2 branch

    best.runtime_sec = elapsed();
    if (out_backup && prev_valid_best.num_sets > 0 && prev_valid_best.valid) {
        *out_backup = std::move(prev_valid_best);
    }
    if (cfg.profile) {
        std::cerr << "[PROFILE] motifs_ms=" << prof.motifs_ms
                  << " warm_ms=" << prof.warm_ms
                  << " exact_ms=" << prof.exact_ms
                  << " extend_ms=" << prof.extend_ms
                  << " overlap_ms=" << prof.overlap_ms
                  << " phase1_ms=" << prof.phase1_ms
                  << " constructive_ms=" << prof.constructive_ms
                  << " alns_ms=" << prof.alns_ms
                  << " validate_ms=" << prof.validate_ms
                  << " checkpoint_ms=" << prof.checkpoint_ms
                  << " proven_ub=" << proven_ub
                  << " eff_upper=" << effective_upper << "\n";
    }
    if (cfg.diagnostics) {
        const double dup_rate = (diag.layouts_seen > 0) ? (static_cast<double>(diag.duplicate_layouts) / diag.layouts_seen) : 0.0;
        nlohmann::json dj = {
            {"n_best", best.num_sets},
            {"proven_ub", proven_ub},
            {"runtime_sec", best.runtime_sec},
            {"time_since_last_improve_sec", best.runtime_sec - diag.last_improve_sec},
            {"candidates_evaluated", stats.candidates_evaluated},
            {"n1_attempts", diag.n1_attempts},
            {"overlap_attempts", diag.overlap_attempts},
            {"layouts_seen", diag.layouts_seen},
            {"unique_layouts", diag.unique_layouts},
            {"duplicate_layouts", diag.duplicate_layouts},
            {"duplicate_rate", dup_rate},
            {"overlap_ms", prof.overlap_ms},
            {"alns_ms", prof.alns_ms},
            {"extend_ms", prof.extend_ms},
            {"nfp_calls", stats.nfp_calls},
            {"nfp_cands_gen", stats.nfp_cands_gen},
            {"nfp_cands_acc", stats.nfp_cands_acc},
            {"nfp_improvements", stats.nfp_improvements},
            {"nfp_failed_insertions", stats.nfp_failed_insertions},
            {"nfp_ms", stats.nfp_ms},
            {"nfp_accurate", cfg.nfp_accurate},
            {"n1_reconstruct_calls", stats.n1_reconstruct_calls},
            {"n1_reconstruct_wins", stats.n1_reconstruct_wins},
            {"stagnation_restarts", stats.stagnation_restarts},
            {"improvements", diag.improvements},
        };
        std::cerr << "[DIAG] " << dj.dump() << "\n";
    }
    if (cfg.telemetry) {
        emit_telemetry_json(best.runtime_sec, best.num_sets, best.waste_area, best.utilization,
                            orig_inst.n_upper, best.strategy, stats.candidates_evaluated, stats.improvements,
                            "done");
    }
    return best;
}

} // namespace nestra
