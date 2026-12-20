#pragma once

#include "nestra/types.hpp"

#include <chrono>
#include <cstdint>
#include <string>
#include <vector>

namespace nestra {

using SteadyClock = std::chrono::steady_clock;

struct PackStats {
    uint64_t candidates_evaluated = 0;
    uint64_t improvements = 0;
    uint64_t nfp_calls = 0;
    uint64_t nfp_cands_gen = 0;
    uint64_t nfp_cands_acc = 0;
    uint64_t nfp_improvements = 0;
    uint64_t nfp_failed_insertions = 0;
    double nfp_ms = 0.0;
    uint64_t n1_reconstruct_calls = 0;
    uint64_t n1_reconstruct_wins = 0;
    uint64_t stagnation_restarts = 0;
};

// Order-independent quantized layout signature for internal deduplication & diversity tracking.
// Never used for input fingerprinting or hardcoded answers.
uint64_t compute_layout_signature(const Instance& inst, const std::vector<Placement>& placements);

struct PackAttemptResult {
    bool complete = false;
    int placed_count = 0;
    int total_required = 0;
    double unplaced_area = 0.0;
    double max_x = 0.0;
    std::vector<Placement> placements;
};

// Ordering modes for Strategy A / D global multi-set packing.
enum class OrderingMode {
    AreaDesc,
    MaxDimDesc,
    BBoxAreaDesc,
    PerimeterDesc,
    ConcavityThenArea,
    WidthDesc,
    RandomWeighted
};

// Discover dynamic compact 2-piece motifs (Strategy E) from input piece geometry.
// Evaluates repeated same-type 180°-rotated pairs (and complementary cross-type pairs).
std::vector<PairMotif> discover_pair_motifs(const Instance& inst,
                                            double clearance,
                                            SteadyClock::time_point deadline,
                                            int max_motifs = 12);

// Assign valid set_id values (1..target_n) to a complete global inventory of placements.
// Returns true if exact required quantities for target_n complete sets were satisfied.
bool assign_set_ids(const Instance& inst, int target_n, std::vector<Placement>& placements);

// Geometry-based specialized solver dispatcher (NO test fingerprinting!).
// Detects mathematical structure strictly from input geometry:
//   - Identical circles (square, horiz/vert hex, stretched-hex, hybrid strip lattices)
//   - Multiple circle sizes (largest-first Apollonian tangency packer)
//   - Pure rectangles (exact grid/mixed-strip 0/90 tiling + MaxRects)
//   - Pure triangles (exact 180-deg complementary parallelogram pairing + strip tiling)
// Returns true if a specialized solver matched and produced `out_res` with `out_n_fit` sets.
bool try_specialized_solver(const Instance& inst,
                            const SolverConfig& cfg,
                            SteadyClock::time_point deadline,
                            PackStats& stats,
                            PackAttemptResult& out_res,
                            int& out_n_fit,
                            std::string& out_strategy);

// Ultra-fast single-pass guillotine/MaxRects warm-start (supports motif macro-blocks!)
// and returns the maximum complete sets achievable (n_fit).
PackAttemptResult pack_fast_warm_start(const Instance& inst,
                                       const SolverConfig& cfg,
                                       const std::vector<PairMotif>& motifs,
                                       SteadyClock::time_point deadline,
                                       PackStats& stats,
                                       int& out_n_fit);

// Deep multi-start motif-aware MaxRects search (BSSF/BL/BLSF/BAF + randomized motif subsets + orderings).
// Each trial runs in ~2-5 ms, allowing thousands of exact-bbox global layouts within the budget!
PackAttemptResult pack_motif_maxrects_search(const Instance& inst,
                                             int target_n,
                                             const SolverConfig& cfg,
                                             const std::vector<PairMotif>& motifs,
                                             uint64_t seed,
                                             int max_trials,
                                             SteadyClock::time_point deadline,
                                             PackStats& stats,
                                             PackAttemptResult* out_best_partial = nullptr);

// Strip-packing transformation (target_n sets in L_relaxed x W -> exact polygon compaction into L x W).
// When max_x <= L, returns a complete validated layout for target_n.
// Otherwise returns the high-density subset strictly inside [0, L] as a partial layout for ALNS/cavity repair.
PackAttemptResult pack_strip_compact_search(const Instance& inst,
                                            int target_n,
                                            const SolverConfig& cfg,
                                            const std::vector<PairMotif>& motifs,
                                            uint64_t seed,
                                            SteadyClock::time_point deadline,
                                            PackStats& stats);

// Upgraded exact cavity/contact reinsertion + compaction for a partial layout produced by MaxRects/Strip.
PackAttemptResult repair_partial_with_compaction(const Instance& inst,
                                                 int target_n,
                                                 const PackAttemptResult& partial,
                                                 const SolverConfig& cfg,
                                                 uint64_t seed,
                                                 SteadyClock::time_point deadline,
                                                 PackStats& stats);

// Zero-allocation rigid translation of a pre-transformed piece.
void translate_piece_into(const TransformedPiece& src, double dx, double dy, TransformedPiece& dst);

// Exact O(|A|+|B|) clearance-expanded convex Minkowski No-Fit Polygon NFP(A, B).
// A and B are CCW convex polygons positioned relative to their own reference origins.
// Returns the boundary of valid/forbidden relative translations (origin_B - origin_A)
// expanded outward by `clearance` (conservative over true convex clearance).
std::vector<Point> compute_minkowski_nfp_convex(const std::vector<Point>& poly_a,
                                                const std::vector<Point>& poly_b,
                                                double clearance);

// V7/V8: Robust ear-clipping + Hertel-Mehlhorn convex decomposition of simple CCW polygons.
// Preserves concave cavities so NFP obstacle unions model true pockets rather than convex hulls.
// Capped cleanly at `max_components` / `max_verts` so 256-vertex polygons stay fast.
std::vector<std::vector<Point>> decompose_polygon_convex(const std::vector<Point>& poly,
                                                         int max_components = 12,
                                                         size_t max_verts = 36);

// V7/V8: Concavity-aware NFP obstacle union components {NFP(A_p, B_q, clearance)}.
// Each component is a clearance-expanded convex Minkowski obstacle; union boundary vertices
// & intersections outside other components expose real concave cavity insertions.
// Note: beveled clearance offset is strictly conservative (>= clearance) for candidate generation;
// every accepted placement MUST pass exact original-geometry validation!
std::vector<std::vector<Point>> compute_concave_nfp_components(const std::vector<Point>& poly_a,
                                                               const std::vector<Point>& poly_b,
                                                               double clearance,
                                                               bool convex_only = false,
                                                               int max_components = 8,
                                                               bool accurate_mode = false);

// Genuine configuration-space NFP + IFP boundary-intersection constructive packer (NO 600-piece cap!).
// Uses SpatialGrid-localized neighbor obstacles for large layouts (600-1200+ pieces),
// concavity-aware convex decomposition union boundaries, and exact double-precision validation.
PackAttemptResult pack_nfp_contact_search(const Instance& inst,
                                          int target_n,
                                          const SolverConfig& cfg,
                                          OrderingMode ordering,
                                          uint64_t seed,
                                          SteadyClock::time_point deadline,
                                          PackStats& stats);

// V7: Large-First Exact Strip-Compact + Real-Cavity Fill.
// 1) Packs core large panels (covering >= 72% set area) in L_relaxed x W using motifs.
// 2) Compacts large panels with exact polygon distance + micro-rotation to pull max_x <= L.
// 3) Inserts medium/small pieces into opened inter-panel gaps & real concave cavities using
//    BitsetGrid + localized NFP boundary-intersection + exact tightening!
PackAttemptResult pack_large_first_cavity_fill(const Instance& inst,
                                               int target_n,
                                               const SolverConfig& cfg,
                                               const std::vector<PairMotif>& motifs,
                                               uint64_t seed,
                                               SteadyClock::time_point deadline,
                                               PackStats& stats);

// Smooth overlap penetration metric (strictly 0.0 iff exact distance >= clearance).
double piece_penetration_metric(const TransformedPiece& a,
                                const TransformedPiece& b,
                                double clearance);

// Targeted n+1 feasibility search via Shrink-and-Resolve Continuous Overlap Minimization
// (Guided Local Search + incremental O(deg) conflict updates + zero-alloc translation +
// contact-snap separation + rotation + relocation + basin-hopping escape).
// Temporary overlaps exist ONLY internally; returns complete=true ONLY when zero exact violations remain!
PackAttemptResult pack_overlap_minimize_n1(const Instance& inst,
                                           int target_n,
                                           const std::vector<Placement>& base_placements,
                                           const std::vector<PairMotif>& motifs,
                                           const SolverConfig& cfg,
                                           uint64_t seed,
                                           SteadyClock::time_point deadline,
                                           PackStats& stats,
                                           int init_mode = -1,
                                           SteadyClock::time_point hard_deadline = SteadyClock::time_point{},
                                           int* out_final_conflicts = nullptr);

// Diversified multi-angle motif banks:
//   Bank 0: standard min_bbox_angle same-type (180/0) + cross-type + 3-piece pocket motifs
//   Bank 1: continuous-angle interlocking motifs (delta in {-20,-12,-6,+6,+12,+20,+-90} deg + edge align)
//   Bank 2: strip-width-matched bank (prioritizing motifs tiling W with high efficiency)
std::vector<std::vector<PairMotif>> discover_diverse_motif_banks(const Instance& inst,
                                                                 double clearance,
                                                                 SteadyClock::time_point deadline,
                                                                 int max_motifs_per_bank = 14);

// Exact-contact placement fallback using TRUE 1.0 mm clearance (no conservative inflation or raster rejection).
// Generates exact boundary, edge-edge, and vertex-edge contact coordinates across rotations.
// Designed for tight/exact-fit configurations where conservative clearance fails.
// Output MUST still pass strict serialized official validation (gap=1.0, eps=1e-6).
PackAttemptResult pack_exact_contact(const Instance& inst,
                                     int target_n,
                                     SteadyClock::time_point deadline,
                                     PackStats& stats,
                                     const std::string& stop_file = "");

// Attempts to reach `target_n = base_n + 1` by compacting an existing valid `base_n`-set layout
// and inserting the remaining 1 complete set into opened space + cavities.
PackAttemptResult try_incremental_extend(const Instance& inst,
                                         int target_n,
                                         const std::vector<Placement>& base_placements,
                                         const SolverConfig& cfg,
                                         uint64_t seed,
                                         SteadyClock::time_point deadline,
                                         PackStats& stats);

// Core constructive packer: attempts to place ALL `target_n * qty[t]` pieces globally (Strategy D).
// Uses Strategy A (BLF/Best-Fit + orderings), optionally Strategy C (adaptive angles),
// Strategy B (contact anchor candidates + exact clearance-aware sliding), and Strategy E (pair motifs).
PackAttemptResult pack_global_constructive(const Instance& inst,
                                           int target_n,
                                           const SolverConfig& cfg,
                                           OrderingMode ordering,
                                           const std::vector<PairMotif>& motifs,
                                           uint64_t seed,
                                           SteadyClock::time_point deadline,
                                           PackStats& stats,
                                           bool use_best_fit_y = false,
                                           bool row_major = false,
                                           bool fine_mode = false);

// Strategy G: Collision-free multi-pass local compaction (slide left, down, diagonal, micro-rotate, optional shake).
// Mutates placements in-place; returns true if max_x or compactness improved.
bool compact_layout(const Instance& inst,
                    std::vector<Placement>& placements,
                    double clearance,
                    SteadyClock::time_point deadline,
                    PackStats& stats,
                    int max_passes = 3,
                    bool try_angle_nudge = true,
                    bool allow_shake = false);

// V8: Localized n+1 Bottleneck Reconstruction starting from a valid n-set incumbent.
// Destroys targeted congested regions, re-compacts with shake + angle nudge, and reinserts
// missing + removed pieces using difficulty/regret ordering + accurate localized concave NFP.
PackAttemptResult pack_localized_n1_reconstruct(const Instance& inst,
                                                int target_n,
                                                const std::vector<Placement>& incumbent_pls,
                                                const SolverConfig& cfg,
                                                uint64_t seed,
                                                SteadyClock::time_point deadline,
                                                PackStats& stats,
                                                int stagnation_level = 0,
                                                std::vector<int>* missing_type_counts = nullptr);

// Strategy F: ALNS / ILS destroy-and-repair attempting to pack ALL remaining unplaced pieces
// for `target_n` sets starting from an incomplete attempt (or full repair).
PackAttemptResult alns_repair(const Instance& inst,
                              int target_n,
                              const PackAttemptResult& initial,
                              const SolverConfig& cfg,
                              uint64_t seed,
                              SteadyClock::time_point deadline,
                              PackStats& stats,
                              int stagnation_level = 0);

} // namespace nestra
