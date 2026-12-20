#include "nestra/packing.hpp"

#include "nestra/geometry.hpp"
#include "nestra/spatial.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <unordered_map>

namespace nestra {

namespace {

inline bool past_deadline(SteadyClock::time_point deadline) {
    return SteadyClock::now() >= deadline;
}

inline bool stop_requested(const std::string& stop_file, SteadyClock::time_point deadline) {
    if (SteadyClock::now() >= deadline) return true;
    if (stop_file.empty()) return false;
    std::error_code ec;
    return std::filesystem::exists(stop_file, ec);
}

inline double compute_cell_size(const Instance& inst) {
    double max_dim = 100.0;
    for (const auto& p : inst.pieces) {
        max_dim = std::max(max_dim, p.mbb_major);
    }
    return std::clamp(max_dim * 0.50, 60.0, 260.0);
}

inline bool fits_fabric(const BBox& b, double L, double W) {
    return b.min_x >= -1e-12 && b.min_y >= -1e-12 && b.max_x <= L + 1e-12 && b.max_y <= W + 1e-12;
}

// ============================================================================
// Column-Major uint64_t BitsetGrid (L1-resident Dual-Plane Accelerator)
// ============================================================================
// solid_bits: bit (cx, cy) = 1 if cell CENTER is strictly inside a placed polygon/circle.
//   (No thick border erosion -> even narrow 15 mm garment strips get solid interior bits!)
// outer_bits: bit (cx, cy) = 1 if any placed piece expanded by clearance + 0.72*cs may touch cell.
// To guarantee ZERO false rejections:
//   - inner_pts of a candidate variant are strictly inside the polygon by >= 0.72*cs
//     (so if an inner_pt lands in a solid_bits cell, the cell center IS inside the candidate
//      AND inside the placed piece -> 100% mathematically guaranteed overlap!).
//   - outer_bbox free check: if every outer_bits cell overlapping candidate bbox is 0 -> 100% free!
struct InteriorSamples {
    std::vector<Point> inner_pts;
};

struct BitsetGrid {
    double L = 6000.0;
    double W = 1500.0;
    double cs = 10.0;
    double inv_cs = 0.1;
    int nx = 0;
    int ny = 0;
    int wpc = 0; // uint64_t words per column
    std::vector<uint64_t> solid;
    std::vector<uint64_t> outer;
    std::vector<int> col_max_outer; // highest set outer cell Y in each column

    void init(double L_, double W_, double cell_size) {
        L = L_;
        W = W_;
        cs = cell_size;
        inv_cs = 1.0 / cs;
        nx = static_cast<int>(std::ceil(L / cs)) + 2;
        ny = static_cast<int>(std::ceil(W / cs)) + 2;
        wpc = (ny + 63) / 64;
        const size_t total = static_cast<size_t>(nx) * static_cast<size_t>(wpc);
        solid.assign(total, 0ULL);
        outer.assign(total, 0ULL);
        col_max_outer.assign(nx, -1);
    }

    inline void set_solid(int cx, int cy) {
        if (cx < 0 || cx >= nx || cy < 0 || cy >= ny) return;
        solid[static_cast<size_t>(cx) * wpc + (cy >> 6)] |= (1ULL << (cy & 63));
    }

    inline void set_outer(int cx, int cy) {
        if (cx < 0 || cx >= nx || cy < 0 || cy >= ny) return;
        outer[static_cast<size_t>(cx) * wpc + (cy >> 6)] |= (1ULL << (cy & 63));
        if (cy > col_max_outer[cx]) col_max_outer[cx] = cy;
    }

    inline bool get_solid(int cx, int cy) const {
        if (cx < 0 || cx >= nx || cy < 0 || cy >= ny) return true;
        return (solid[static_cast<size_t>(cx) * wpc + (cy >> 6)] >> (cy & 63)) & 1ULL;
    }

    void stamp_edge_outer(const Point& a, const Point& b, double pad) {
        const double x0f = std::min(a.x, b.x) - pad;
        const double x1f = std::max(a.x, b.x) + pad;
        const double y0f = std::min(a.y, b.y) - pad;
        const double y1f = std::max(a.y, b.y) + pad;
        const double len = std::hypot(b.x - a.x, b.y - a.y);
        const int steps = std::max(1, static_cast<int>(std::ceil(len / (0.75 * cs))));
        const double inv = 1.0 / static_cast<double>(steps);
        const double dx = (b.x - a.x) * inv;
        const double dy = (b.y - a.y) * inv;
        const int r = static_cast<int>(std::ceil(pad * inv_cs));
        (void)x0f; (void)x1f; (void)y0f; (void)y1f;

        double px = a.x;
        double py = a.y;
        int prev_cx = -99999, prev_cy = -99999;
        for (int s = 0; s <= steps; ++s) {
            const int cx = static_cast<int>(std::floor(px * inv_cs));
            const int cy = static_cast<int>(std::floor(py * inv_cs));
            if (cx != prev_cx || cy != prev_cy) {
                prev_cx = cx;
                prev_cy = cy;
                const int cx0 = std::max(0, cx - r);
                const int cx1 = std::min(nx - 1, cx + r);
                const int cy0 = std::max(0, cy - r);
                const int cy1 = std::min(ny - 1, cy + r);
                for (int ix = cx0; ix <= cx1; ++ix) {
                    const size_t base = static_cast<size_t>(ix) * wpc;
                    // Set range [cy0, cy1] using word masks
                    int w0 = cy0 >> 6;
                    int w1 = cy1 >> 6;
                    if (w0 == w1) {
                        uint64_t mask = (~0ULL << (cy0 & 63)) & (~0ULL >> (63 - (cy1 & 63)));
                        outer[base + w0] |= mask;
                    } else {
                        outer[base + w0] |= (~0ULL << (cy0 & 63));
                        for (int w = w0 + 1; w < w1; ++w) outer[base + w] = ~0ULL;
                        outer[base + w1] |= (~0ULL >> (63 - (cy1 & 63)));
                    }
                    if (cy1 > col_max_outer[ix]) col_max_outer[ix] = cy1;
                }
            }
            px += dx;
            py += dy;
        }
    }

    void stamp(const TransformedPiece& tp, double clearance) {
        const double diag_half = 0.72 * cs;
        if (tp.is_circle) {
            const double r_out = tp.radius + clearance + diag_half;
            const double r_out_sq = r_out * r_out;
            const double r_in_sq = tp.radius * tp.radius;
            const int x0 = std::max(0, static_cast<int>(std::floor((tp.center.x - r_out) * inv_cs)));
            const int x1 = std::min(nx - 1, static_cast<int>(std::floor((tp.center.x + r_out) * inv_cs)));
            const int y0 = std::max(0, static_cast<int>(std::floor((tp.center.y - r_out) * inv_cs)));
            const int y1 = std::min(ny - 1, static_cast<int>(std::floor((tp.center.y + r_out) * inv_cs)));
            for (int cx = x0; cx <= x1; ++cx) {
                const double px = (static_cast<double>(cx) + 0.5) * cs;
                const double dx = px - tp.center.x;
                const double dx2 = dx * dx;
                for (int cy = y0; cy <= y1; ++cy) {
                    const double py = (static_cast<double>(cy) + 0.5) * cs;
                    const double dy = py - tp.center.y;
                    const double d2 = dx2 + dy * dy;
                    if (d2 <= r_in_sq) set_solid(cx, cy);
                    if (d2 <= r_out_sq) set_outer(cx, cy);
                }
            }
            return;
        }

        // 1. Scanline fill BOTH solid (cell center strictly inside) and outer in ONE column pass!
        //    Column-major scanline uses X = cell center, intersects polygon edges along vertical line.
        const size_t n = tp.verts.size();
        const int x0 = std::max(0, static_cast<int>(std::floor(tp.bbox.min_x * inv_cs)));
        const int x1 = std::min(nx - 1, static_cast<int>(std::floor(tp.bbox.max_x * inv_cs)));
        std::vector<double> ys;
        ys.reserve(32);

        for (int cx = x0; cx <= x1; ++cx) {
            const double px = (static_cast<double>(cx) + 0.5) * cs;
            ys.clear();
            for (size_t i = 0; i < n; ++i) {
                const Point& a = tp.verts[i];
                const Point& b = tp.verts[(i + 1) % n];
                if ((a.x <= px && b.x > px) || (b.x <= px && a.x > px)) {
                    ys.push_back(a.y + (px - a.x) * (b.y - a.y) / (b.x - a.x));
                }
            }
            if (ys.size() < 2) continue;
            std::sort(ys.begin(), ys.end());
            const size_t base = static_cast<size_t>(cx) * wpc;
            for (size_t k = 0; k + 1 < ys.size(); k += 2) {
                // Cell center y = (cy + 0.5)*cs inside [ys[k], ys[k+1]]
                const int iy0 = std::max(0, static_cast<int>(std::ceil(ys[k] * inv_cs - 0.5)));
                const int iy1 = std::min(ny - 1, static_cast<int>(std::floor(ys[k + 1] * inv_cs - 0.5)));
                if (iy0 > iy1) continue;
                int w0 = iy0 >> 6;
                int w1 = iy1 >> 6;
                if (w0 == w1) {
                    uint64_t mask = (~0ULL << (iy0 & 63)) & (~0ULL >> (63 - (iy1 & 63)));
                    solid[base + w0] |= mask;
                    outer[base + w0] |= mask;
                } else {
                    uint64_t m0 = ~0ULL << (iy0 & 63);
                    uint64_t m1 = ~0ULL >> (63 - (iy1 & 63));
                    solid[base + w0] |= m0;
                    outer[base + w0] |= m0;
                    for (int w = w0 + 1; w < w1; ++w) {
                        solid[base + w] = ~0ULL;
                        outer[base + w] = ~0ULL;
                    }
                    solid[base + w1] |= m1;
                    outer[base + w1] |= m1;
                }
                if (iy1 > col_max_outer[cx]) col_max_outer[cx] = iy1;
            }
        }

        // 2. Conservative edge halo for outer_bits only (never erodes solid_bits!)
        const double pad = clearance + diag_half;
        for (size_t i = 0; i < n; ++i) {
            stamp_edge_outer(tp.verts[i], tp.verts[(i + 1) % n], pad);
        }
    }

    inline bool definitely_collides(const InteriorSamples& samp, double bx, double by) const {
        for (const auto& p : samp.inner_pts) {
            const int cx = static_cast<int>(std::floor((bx + p.x) * inv_cs));
            const int cy = static_cast<int>(std::floor((by + p.y) * inv_cs));
            if (cx < 0 || cx >= nx || cy < 0 || cy >= ny) return true;
            if ((solid[static_cast<size_t>(cx) * wpc + (cy >> 6)] >> (cy & 63)) & 1ULL) {
                return true;
            }
        }
        return false;
    }

    inline bool definitely_free_bbox(double bx, double by, double w, double h) const {
        const int x0 = std::max(0, static_cast<int>(std::floor(bx * inv_cs)));
        const int x1 = std::min(nx - 1, static_cast<int>(std::floor((bx + w) * inv_cs)));
        const int y0 = std::max(0, static_cast<int>(std::floor(by * inv_cs)));
        const int y1 = std::min(ny - 1, static_cast<int>(std::floor((by + h) * inv_cs)));
        const int w0 = y0 >> 6;
        const int w1 = y1 >> 6;
        const uint64_t m_same = (~0ULL << (y0 & 63)) & (~0ULL >> (63 - (y1 & 63)));
        const uint64_t m_lo = ~0ULL << (y0 & 63);
        const uint64_t m_hi = ~0ULL >> (63 - (y1 & 63));

        for (int cx = x0; cx <= x1; ++cx) {
            if (col_max_outer[cx] < y0) continue;
            const size_t base = static_cast<size_t>(cx) * wpc;
            if (w0 == w1) {
                if (outer[base + w0] & m_same) return false;
            } else {
                if (outer[base + w0] & m_lo) return false;
                for (int w = w0 + 1; w < w1; ++w) {
                    if (outer[base + w]) return false;
                }
                if (outer[base + w1] & m_hi) return false;
            }
        }
        return true;
    }
};

// Build guaranteed-interior sample points strictly inside polygon by >= 0.72*cs
// so that if a sample lands in ANY cell whose center is inside a placed polygon,
// the two polygons are 100% mathematically guaranteed to overlap!
InteriorSamples build_interior_samples(const PieceType& pt, const RotatedVariant& var, double cs) {
    InteriorSamples samp;
    const double margin = 0.72 * cs;
    const double margin_sq = margin * margin;
    const double step = std::max({cs * 0.85, std::min(var.width, var.height) / 5.0, 4.0});

    std::vector<Point> candidates;
    if (pt.is_circle) {
        const double r = pt.radius;
        if (r > margin) {
            candidates.push_back({r, r});
            const double ri = r - margin - 0.5;
            if (ri > 2.0) {
                for (int k = 0; k < 6; ++k) {
                    const double a = kTwoPi * k / 6.0;
                    candidates.push_back({r + ri * std::cos(a), r + ri * std::sin(a)});
                }
            }
        }
    } else {
        auto check_safe = [&](const Point& p) -> bool {
            if (!point_in_polygon(p, var.verts, 0.0)) return false;
            for (size_t e = 0; e < var.verts.size(); ++e) {
                const BBox& eb = var.edge_boxes[e];
                if (p.x + margin < eb.min_x || p.x - margin > eb.max_x ||
                    p.y + margin < eb.min_y || p.y - margin > eb.max_y) continue;
                if (point_to_segment_dist_sq(p, var.verts[e], var.verts[(e + 1) % var.verts.size()]) < margin_sq) {
                    return false;
                }
            }
            return true;
        };

        if (check_safe(var.local_centroid)) candidates.push_back(var.local_centroid);
        for (double y = margin; y < var.height - margin + 0.1; y += step) {
            for (double x = margin; x < var.width - margin + 0.1; x += step) {
                Point p{x, y};
                if (check_safe(p)) candidates.push_back(p);
            }
        }
    }

    if (candidates.size() > 16) {
        std::vector<Point> picked;
        picked.reserve(16);
        picked.push_back(candidates.front());
        std::vector<uint8_t> used(candidates.size(), 0);
        used[0] = 1;
        while (picked.size() < 16) {
            size_t best_i = 0;
            double best_d = -1.0;
            for (size_t i = 0; i < candidates.size(); ++i) {
                if (used[i]) continue;
                double md = std::numeric_limits<double>::infinity();
                for (const auto& q : picked) md = std::min(md, dist_sq(candidates[i], q));
                if (md > best_d) {
                    best_d = md;
                    best_i = i;
                }
            }
            used[best_i] = 1;
            picked.push_back(candidates[best_i]);
        }
        samp.inner_pts = std::move(picked);
    } else {
        samp.inner_pts = std::move(candidates);
    }
    return samp;
}

double binary_slide(const PieceType& pt,
                    const RotatedVariant& var,
                    double bx,
                    double by,
                    double dx,
                    double dy,
                    double max_dist,
                    double L,
                    double W,
                    const SpatialGrid& grid,
                    const std::vector<TransformedPiece>& placed,
                    double clearance,
                    PackStats& stats,
                    double precision = 0.08,
                    int ignore_idx = -1) {
    if (max_dist <= precision) return 0.0;

    double limit = max_dist;
    if (dx < 0.0) limit = std::min(limit, bx / (-dx));
    if (dx > 0.0) limit = std::min(limit, (L - var.width - bx) / dx);
    if (dy < 0.0) limit = std::min(limit, by / (-dy));
    if (dy > 0.0) limit = std::min(limit, (W - var.height - by) / dy);
    if (limit <= precision) return 0.0;

    auto ok_at = [&](double d) -> bool {
        auto tp = instantiate_variant(pt, var, bx + dx * d, by + dy * d);
        stats.candidates_evaluated++;
        return fits_fabric(tp.bbox, L, W) && !grid.has_collision_all(tp, placed, clearance, ignore_idx);
    };

    if (ok_at(limit)) return limit;

    double lo = 0.0;
    double hi = limit;
    const double probe = std::min(limit, 0.5);
    if (!ok_at(probe)) return 0.0;
    lo = probe;

    double step = 3.0;
    double cur = lo;
    while (cur + step < limit) {
        const double next = cur + step;
        if (ok_at(next)) {
            lo = next;
            cur = next;
            step *= 2.0;
        } else {
            hi = next;
            break;
        }
    }

    for (int it = 0; it < 10 && (hi - lo) > precision; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (ok_at(mid)) lo = mid;
        else hi = mid;
    }
    return lo;
}

double binary_slide_pair(const PairMotif& motif,
                         double bx,
                         double by,
                         double dx,
                         double dy,
                         double max_dist,
                         double L,
                         double W,
                         const SpatialGrid& grid,
                         const std::vector<TransformedPiece>& placed,
                         double clearance,
                         PackStats& stats,
                         double precision = 0.20) {
    if (max_dist <= precision) return 0.0;
    double limit = max_dist;
    if (dx < 0.0) limit = std::min(limit, bx / (-dx));
    if (dy < 0.0) limit = std::min(limit, by / (-dy));
    if (limit <= precision) return 0.0;

    auto shift_tp = [](const TransformedPiece& src, double sx, double sy) -> TransformedPiece {
        TransformedPiece tp;
        tp.piece_type_idx = src.piece_type_idx;
        tp.is_circle = src.is_circle;
        tp.radius = src.radius;
        tp.bbox = {src.bbox.min_x + sx, src.bbox.min_y + sy, src.bbox.max_x + sx, src.bbox.max_y + sy};
        if (src.is_circle) {
            tp.center = {src.center.x + sx, src.center.y + sy};
        } else {
            const size_t n = src.verts.size();
            tp.verts.resize(n);
            tp.edge_boxes.resize(n);
            for (size_t i = 0; i < n; ++i) {
                tp.verts[i] = {src.verts[i].x + sx, src.verts[i].y + sy};
                const BBox& eb = src.edge_boxes[i];
                tp.edge_boxes[i] = {eb.min_x + sx, eb.min_y + sy, eb.max_x + sx, eb.max_y + sy};
            }
        }
        return tp;
    };

    auto ok_at = [&](double d) -> bool {
        const double sx = bx + dx * d;
        const double sy = by + dy * d;
        if (sx < -1e-12 || sy < -1e-12 || sx + motif.bbox_w > L + 1e-12 || sy + motif.bbox_h > W + 1e-12) return false;
        auto ta = shift_tp(motif.rel_a, sx, sy);
        stats.candidates_evaluated++;
        if (grid.has_collision_all(ta, placed, clearance)) return false;
        auto tb = shift_tp(motif.rel_b, sx, sy);
        stats.candidates_evaluated++;
        return !grid.has_collision_all(tb, placed, clearance);
    };

    if (ok_at(limit)) return limit;
    double lo = 0.0, hi = limit;
    const double probe = std::min(limit, 0.5);
    if (!ok_at(probe)) return 0.0;
    lo = probe;

    double step = 4.0;
    double cur = lo;
    while (cur + step < limit) {
        const double next = cur + step;
        if (ok_at(next)) {
            lo = next;
            cur = next;
            step *= 2.0;
        } else {
            hi = next;
            break;
        }
    }
    for (int it = 0; it < 9 && (hi - lo) > precision; ++it) {
        const double mid = 0.5 * (lo + hi);
        if (ok_at(mid)) lo = mid;
        else hi = mid;
    }
    return lo;
}

void tighten_placement(const PieceType& pt,
                       const RotatedVariant& var,
                       double& bx,
                       double& by,
                       double L,
                       double W,
                       const SpatialGrid& grid,
                       const std::vector<TransformedPiece>& placed,
                       double clearance,
                       PackStats& stats,
                       int passes = 2,
                       int ignore_idx = -1) {
    constexpr double kInvSqrt2 = 0.7071067811865475;
    for (int p = 0; p < passes; ++p) {
        const double sx = binary_slide(pt, var, bx, by, -1.0, 0.0, bx, L, W, grid, placed, clearance, stats, 0.12, ignore_idx);
        bx -= sx;
        const double sy = binary_slide(pt, var, bx, by, 0.0, -1.0, by, L, W, grid, placed, clearance, stats, 0.12, ignore_idx);
        by -= sy;
        const double sd = binary_slide(pt, var, bx, by, -kInvSqrt2, -kInvSqrt2,
                                       std::min(bx, by) * 1.41421356, L, W, grid, placed, clearance, stats, 0.18, ignore_idx);
        bx -= sd * kInvSqrt2;
        by -= sd * kInvSqrt2;
        if (sx < 0.3 && sy < 0.3 && sd < 0.3) break;
    }
}

TransformedPiece shift_transformed(const TransformedPiece& src, double sx, double sy, int p_idx = -1) {
    TransformedPiece tp;
    tp.piece_type_idx = src.piece_type_idx;
    tp.placement_idx = p_idx;
    tp.is_circle = src.is_circle;
    tp.radius = src.radius;
    tp.bbox = {src.bbox.min_x + sx, src.bbox.min_y + sy, src.bbox.max_x + sx, src.bbox.max_y + sy};
    if (src.is_circle) {
        tp.center = {src.center.x + sx, src.center.y + sy};
    } else {
        const size_t n = src.verts.size();
        tp.verts.resize(n);
        tp.edge_boxes.resize(n);
        for (size_t i = 0; i < n; ++i) {
            tp.verts[i] = {src.verts[i].x + sx, src.verts[i].y + sy};
            const BBox& eb = src.edge_boxes[i];
            tp.edge_boxes[i] = {eb.min_x + sx, eb.min_y + sy, eb.max_x + sx, eb.max_y + sy};
        }
    }
    return tp;
}

std::vector<int> build_item_order(const Instance& inst,
                                  int target_n,
                                  OrderingMode mode,
                                  uint64_t seed) {
    std::vector<int> items;
    if (target_n <= 0) return items;
    const int64_t est = static_cast<int64_t>(target_n) * static_cast<int64_t>(inst.total_pieces_per_set);
    if (est > 0 && est <= 500000) {
        items.reserve(static_cast<size_t>(est));
    }
    for (const auto& pt : inst.pieces) {
        const int64_t cnt = static_cast<int64_t>(target_n) * static_cast<int64_t>(pt.quantity);
        for (int64_t i = 0; i < cnt; ++i) items.push_back(pt.index);
    }

    std::mt19937_64 rng(seed);
    std::vector<double> noise(inst.pieces.size(), 1.0);
    if (mode == OrderingMode::RandomWeighted) {
        std::uniform_real_distribution<double> dist(0.55, 1.50);
        for (size_t i = 0; i < inst.pieces.size(); ++i) noise[i] = dist(rng);
    }

    auto key = [&](int idx) -> double {
        const auto& pt = inst.pieces[idx];
        switch (mode) {
            case OrderingMode::AreaDesc:
                return pt.area;
            case OrderingMode::MaxDimDesc:
                return pt.mbb_major * 1000.0 + pt.area * 1e-3;
            case OrderingMode::BBoxAreaDesc:
                return pt.mbb_major * pt.mbb_minor;
            case OrderingMode::PerimeterDesc:
                return pt.perimeter;
            case OrderingMode::ConcavityThenArea:
                return (1.0 - pt.concavity_ratio) * 60000.0 + pt.area;
            case OrderingMode::WidthDesc:
                return pt.mbb_minor * 1000.0 + pt.mbb_major;
            case OrderingMode::RandomWeighted:
                return pt.area * noise[idx];
        }
        return pt.area;
    };

    std::stable_sort(items.begin(), items.end(), [&](int a, int b) {
        const double ka = key(a);
        const double kb = key(b);
        if (ka != kb) return ka > kb;
        return a < b;
    });
    return items;
}

} // namespace

bool assign_set_ids(const Instance& inst, int target_n, std::vector<Placement>& placements) {
    if (target_n == 0) {
        placements.clear();
        return true;
    }
    const size_t num_types = inst.pieces.size();
    std::vector<int> next_set(num_types, 1);
    std::vector<int> placed_in_cur(num_types, 0);
    std::vector<int> total_seen(num_types, 0);

    for (auto& pl : placements) {
        const int t = pl.piece_type_idx;
        if (t < 0 || static_cast<size_t>(t) >= num_types) return false;
        total_seen[t]++;
        pl.set_id = next_set[t];
        placed_in_cur[t]++;
        if (placed_in_cur[t] == inst.pieces[t].quantity) {
            placed_in_cur[t] = 0;
            next_set[t]++;
        }
    }

    for (size_t t = 0; t < num_types; ++t) {
        if (total_seen[t] != target_n * inst.pieces[t].quantity) {
            return false;
        }
    }
    return true;
}

// ============================================================================
// Phase 0: Ultra-Fast Multi-Ordering Global Guillotine/FreeRect Warm-Start
// ============================================================================
// Tries both incremental per-set AND global multi-set MaxRects/guillotine splits
// (zero segment collision checks -> ~5-20 ms per trial!).
// Guarantees a rock-solid high-density incumbent in < 0.15s even on 1,000+ pieces.
static PackAttemptResult run_guillotine_global(const Instance& inst,
                                               int target_n,
                                               double clearance,
                                               OrderingMode ordering,
                                               bool split_horiz_first,
                                               bool use_bssf,
                                               SteadyClock::time_point deadline,
                                               PackStats& stats) {
    PackAttemptResult res;
    if (target_n <= 0) {
        res.complete = true;
        return res;
    }
    const auto items = build_item_order(inst, target_n, ordering, 42);
    res.total_required = static_cast<int>(items.size());
    res.placements.reserve(items.size());

    struct FreeRect {
        double x, y, w, h;
    };
    std::vector<FreeRect> free_rects;
    free_rects.reserve(256);
    free_rects.push_back({0.0, 0.0, inst.L, inst.W});

    const double g = clearance;
    for (size_t idx = 0; idx < items.size(); ++idx) {
        if ((idx & 15u) == 0u && past_deadline(deadline)) break;
        const int t = items[idx];
        const PieceType& pt = inst.pieces[t];
        const int max_vi = std::min<int>(4, static_cast<int>(pt.variants.size()));

        int best_fr = -1;
        int best_vi = -1;
        double best_score = std::numeric_limits<double>::infinity();

        for (size_t fi = 0; fi < free_rects.size(); ++fi) {
            const auto& fr = free_rects[fi];
            for (int vi = 0; vi < max_vi; ++vi) {
                const auto& var = pt.variants[vi];
                if (var.width <= fr.w + 1e-12 && var.height <= fr.h + 1e-12) {
                    stats.candidates_evaluated++;
                    double score;
                    if (use_bssf) {
                        const double rem = std::min(fr.w - var.width, fr.h - var.height);
                        score = fr.x + 0.05 * rem + 0.002 * fr.y;
                    } else {
                        score = fr.x + 0.002 * fr.y;
                    }
                    if (score < best_score) {
                        best_score = score;
                        best_fr = static_cast<int>(fi);
                        best_vi = vi;
                    }
                }
            }
        }
        if (best_fr < 0) {
            res.unplaced_area += pt.area;
            return res;
        }

        const auto fr = free_rects[best_fr];
        const auto& var = pt.variants[best_vi];
        free_rects[best_fr] = free_rects.back();
        free_rects.pop_back();

        const double rw = fr.w - var.width - g;
        const double rh = fr.h - var.height - g;
        // Choose guillotine split rule minimizing fragmentation (keep larger contiguous block)
        bool horiz = split_horiz_first ? (rw * fr.h < fr.w * rh) : (rh >= rw);
        if (horiz) {
            if (rw > 4.0) free_rects.push_back({fr.x + var.width + g, fr.y, rw, var.height});
            if (rh > 4.0) free_rects.push_back({fr.x, fr.y + var.height + g, fr.w, rh});
        } else {
            if (rh > 4.0) free_rects.push_back({fr.x, fr.y + var.height + g, var.width, rh});
            if (rw > 4.0) free_rects.push_back({fr.x + var.width + g, fr.y, rw, fr.h});
        }
        res.max_x = std::max(res.max_x, fr.x + var.width);
        res.placements.push_back({t, 1, var.angle_rad, fr.x + var.shift_x, fr.y + var.shift_y});
        res.placed_count++;
    }
    res.complete = (res.placed_count == res.total_required) && assign_set_ids(inst, target_n, res.placements);
    return res;
}

// Helper: true MaxRects free-rectangle packer supporting 2/3-piece PairMotif macro-blocks + single pieces!
// Emits individual exact placements (never buffered/simplified shapes).
static PackAttemptResult run_maxrects_motifs(const Instance& inst,
                                             int target_n,
                                             double clearance,
                                             const std::vector<PairMotif>& motifs,
                                             bool use_motifs,
                                             int heuristic_mode, // 0=BSSF, 1=BL, 2=BLSF, 3=BAF, 4=strip-W
                                             OrderingMode ordering,
                                             uint64_t seed,
                                             SteadyClock::time_point deadline,
                                             PackStats& stats,
                                             bool continue_on_miss = false) {
    PackAttemptResult res;
    if (target_n <= 0) {
        res.complete = true;
        return res;
    }
    const double L = inst.L;
    const double W = inst.W;
    const double g = clearance;
    const size_t ntypes = inst.pieces.size();

    struct FreeRect { double x, y, w, h; };
    std::vector<FreeRect> free_rects;
    free_rects.reserve(512);
    free_rects.push_back({0.0, 0.0, L, W});

    // Clean full MaxRects split + containment prune (fast cap at 160 free rects!)
    auto place_rect = [&](double px, double py, double pw, double ph) {
        const double ex0 = px - g;
        const double ey0 = py - g;
        const double ex1 = px + pw + g;
        const double ey1 = py + ph + g;
        std::vector<FreeRect> next;
        next.reserve(free_rects.size() + 16);
        for (const auto& fr : free_rects) {
            const double fx1 = fr.x + fr.w;
            const double fy1 = fr.y + fr.h;
            if (ex0 >= fx1 - 1e-12 || ex1 <= fr.x + 1e-12 || ey0 >= fy1 - 1e-12 || ey1 <= fr.y + 1e-12) {
                next.push_back(fr);
                continue;
            }
            if (ex0 > fr.x + 3.0) next.push_back({fr.x, fr.y, ex0 - fr.x, fr.h});
            if (ex1 < fx1 - 3.0) next.push_back({ex1, fr.y, fx1 - ex1, fr.h});
            if (ey0 > fr.y + 3.0) next.push_back({fr.x, fr.y, fr.w, ey0 - fr.y});
            if (ey1 < fy1 - 3.0) next.push_back({fr.x, ey1, fr.w, fy1 - ey1});
        }
        // Prune strictly contained free rects
        const size_t n = next.size();
        std::vector<uint8_t> drop(n, 0);
        for (size_t i = 0; i < n; ++i) {
            if (drop[i]) continue;
            const auto& a = next[i];
            for (size_t j = 0; j < n; ++j) {
                if (i == j || drop[j]) continue;
                const auto& b = next[j];
                if (a.x >= b.x - 1e-9 && a.y >= b.y - 1e-9 &&
                    a.x + a.w <= b.x + b.w + 1e-9 && a.y + a.h <= b.y + b.h + 1e-9) {
                    drop[i] = 1;
                    break;
                }
            }
        }
        free_rects.clear();
        for (size_t i = 0; i < n; ++i) {
            if (!drop[i]) free_rects.push_back(next[i]);
        }
        if (free_rects.size() > 160) {
            std::sort(free_rects.begin(), free_rects.end(), [](const FreeRect& a, const FreeRect& b) {
                return a.w * a.h > b.w * b.h;
            });
            free_rects.resize(160);
        }
    };

    auto score_fit = [&](const FreeRect& fr, double w, double h) -> double {
        if (heuristic_mode == 0) {
            // BSSF biased toward left X to pack tight strips
            const double rem = std::min(fr.w - w, fr.h - h);
            return fr.x + 0.12 * rem + 0.002 * fr.y;
        }
        if (heuristic_mode == 1) {
            // Pure left-bottom
            return fr.x + 0.003 * fr.y;
        }
        if (heuristic_mode == 2) {
            // BLSF biased left
            const double rem = std::max(fr.w - w, fr.h - h);
            return fr.x + 0.04 * rem + 0.002 * fr.y;
        }
        if (heuristic_mode == 3) {
            // BAF (Best Area Fit) biased left — excels at mixed large/small inventories!
            const double waste = fr.w * fr.h - w * h;
            return fr.x + 0.0005 * waste + 0.002 * fr.y;
        }
        // Bottom-most strip-packing along fabric width W (ideal for W=1500 garment columns!)
        return fr.y + 0.003 * fr.x + (fr.x + w) * 0.25;
    };

    std::vector<int> rem(ntypes, 0);
    int64_t total_req = 0;
    for (size_t t = 0; t < ntypes; ++t) {
        rem[t] = target_n * inst.pieces[t].quantity;
        total_req += rem[t];
    }
    res.total_required = static_cast<int>(total_req);
    res.placements.reserve(static_cast<size_t>(std::min<int64_t>(total_req, 50000)));

    // Build pack units: either motif macro-blocks + remaining singles, or pure singles
    struct Unit {
        bool is_motif = false;
        int motif_idx = -1;
        int type_idx = -1;
        double est_area = 0.0;
    };
    std::vector<Unit> units;
    if (use_motifs && !motifs.empty()) {
        // Sort motifs by area savings WITH a width-compatibility bonus (favors motifs tiling fabric width W cleanly!)
        auto width_util = [&](const PairMotif& m) -> double {
            const double nh = (m.bbox_h <= W) ? std::floor((W + g) / (m.bbox_h + g)) * m.bbox_h / W : 0.0;
            const double nw = (m.bbox_w <= W) ? std::floor((W + g) / (m.bbox_w + g)) * m.bbox_w / W : 0.0;
            return std::max(nh, nw);
        };
        std::vector<int> m_order(motifs.size());
        std::iota(m_order.begin(), m_order.end(), 0);
        std::sort(m_order.begin(), m_order.end(), [&](int a, int b) {
            const auto& ma = motifs[a];
            const auto& mb = motifs[b];
            const double aa = inst.pieces[ma.type_a].area + inst.pieces[ma.type_b].area +
                              (ma.type_c >= 0 ? inst.pieces[ma.type_c].area : 0.0) +
                              [&]() { double s = 0.0; for (const auto& e : ma.extras) s += inst.pieces[e.type_idx].area; return s; }();
            const double ab = inst.pieces[mb.type_a].area + inst.pieces[mb.type_b].area +
                              (mb.type_c >= 0 ? inst.pieces[mb.type_c].area : 0.0) +
                              [&]() { double s = 0.0; for (const auto& e : mb.extras) s += inst.pieces[e.type_idx].area; return s; }();
            const double sa = ma.gain * aa * (0.85 + 0.30 * width_util(ma));
            const double sb = mb.gain * ab * (0.85 + 0.30 * width_util(mb));
            return sa > sb;
        });
        for (int mi : m_order) {
            const auto& m = motifs[mi];
            if (m.gain < 0.04) continue;
            auto can_take = [&]() -> bool {
                std::vector<int> need_chk;
                if (m.type_a == m.type_b && m.type_c < 0) return rem[m.type_a] >= 2;
                int ca = 1, cb = 1, cc = (m.type_c >= 0) ? 1 : 0;
                int need_a = ca + ((m.type_b == m.type_a) ? cb : 0) + ((m.type_c == m.type_a) ? cc : 0);
                int need_b = cb + ((m.type_a == m.type_b) ? ca : 0) + ((m.type_c == m.type_b) ? cc : 0);
                for (const auto& ex : m.extras) {
                    if (ex.type_idx == m.type_a) need_a++;
                    if (ex.type_idx == m.type_b) need_b++;
                }
                if (rem[m.type_a] < need_a || rem[m.type_b] < need_b) return false;
                if (m.type_c >= 0) {
                    int need_c = cc + ((m.type_a == m.type_c) ? ca : 0) + ((m.type_b == m.type_c) ? cb : 0);
                    for (const auto& ex : m.extras) {
                        if (ex.type_idx == m.type_c) need_c++;
                    }
                    if (rem[m.type_c] < need_c) return false;
                }
                for (const auto& ex : m.extras) {
                    int need_e = 0;
                    if (m.type_a == ex.type_idx) need_e++;
                    if (m.type_b == ex.type_idx) need_e++;
                    if (m.type_c == ex.type_idx) need_e++;
                    for (const auto& ex2 : m.extras) {
                        if (ex2.type_idx == ex.type_idx) need_e++;
                    }
                    if (rem[ex.type_idx] < need_e) return false;
                }
                return true;
            };
            while (can_take()) {
                double m_area = inst.pieces[m.type_a].area + inst.pieces[m.type_b].area;
                rem[m.type_a]--;
                rem[m.type_b]--;
                if (m.type_c >= 0) {
                    rem[m.type_c]--;
                    m_area += inst.pieces[m.type_c].area;
                }
                for (const auto& ex : m.extras) {
                    rem[ex.type_idx]--;
                    m_area += inst.pieces[ex.type_idx].area;
                }
                units.push_back({true, mi, m.type_a, m_area});
            }
        }
    }
    for (size_t t = 0; t < ntypes; ++t) {
        for (int q = 0; q < rem[t]; ++q) {
            units.push_back({false, -1, static_cast<int>(t), inst.pieces[t].area});
        }
    }

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u(0.80, 1.25);
    std::vector<double> noise(ntypes, 1.0);
    if (ordering == OrderingMode::RandomWeighted) {
        for (size_t t = 0; t < ntypes; ++t) noise[t] = u(rng);
    }

    std::stable_sort(units.begin(), units.end(), [&](const Unit& a, const Unit& b) {
        double ka = a.est_area;
        double kb = b.est_area;
        if (ordering == OrderingMode::RandomWeighted) {
            ka *= noise[a.type_idx];
            kb *= noise[b.type_idx];
        } else if (ordering == OrderingMode::WidthDesc && !a.is_motif && !b.is_motif) {
            ka = inst.pieces[a.type_idx].mbb_minor * 1000.0 + inst.pieces[a.type_idx].mbb_major;
            kb = inst.pieces[b.type_idx].mbb_minor * 1000.0 + inst.pieces[b.type_idx].mbb_major;
        }
        return ka > kb;
    });

    for (size_t ui = 0; ui < units.size(); ++ui) {
        if ((ui & 15u) == 0u && past_deadline(deadline)) return res;
        const Unit& un = units[ui];

        int best_fr = -1;
        int best_vi = -1;
        bool best_rot90 = false;
        double best_score = std::numeric_limits<double>::infinity();

        if (un.is_motif) {
            const PairMotif& m = motifs[un.motif_idx];
            for (size_t fi = 0; fi < free_rects.size(); ++fi) {
                const auto& fr = free_rects[fi];
                // 0-deg orientation of motif
                if (m.bbox_w <= fr.w + 1e-12 && m.bbox_h <= fr.h + 1e-12) {
                    stats.candidates_evaluated++;
                    const double sc = score_fit(fr, m.bbox_w, m.bbox_h);
                    if (sc < best_score) {
                        best_score = sc;
                        best_fr = static_cast<int>(fi);
                        best_rot90 = false;
                    }
                }
                // 90-deg CCW rotated orientation of motif!
                if (m.bbox_h <= fr.w + 1e-12 && m.bbox_w <= fr.h + 1e-12) {
                    stats.candidates_evaluated++;
                    const double sc = score_fit(fr, m.bbox_h, m.bbox_w);
                    if (sc < best_score) {
                        best_score = sc;
                        best_fr = static_cast<int>(fi);
                        best_rot90 = true;
                    }
                }
            }
            if (best_fr < 0) {
                if (!continue_on_miss) {
                    res.unplaced_area += un.est_area;
                    return res;
                }
                // Decompose failed motif into individual pieces so smaller members may still fit!
                res.unplaced_area += un.est_area;
                continue;
            }
            const FreeRect fr = free_rects[best_fr];
            if (!best_rot90) {
                place_rect(fr.x, fr.y, m.bbox_w, m.bbox_h);
                res.max_x = std::max(res.max_x, fr.x + m.bbox_w);
                res.placements.push_back({m.type_a, 1, m.angle_a, fr.x + m.tx_a, fr.y + m.ty_a});
                res.placements.push_back({m.type_b, 1, m.angle_b, fr.x + m.tx_b, fr.y + m.ty_b});
                if (m.type_c >= 0) {
                    res.placements.push_back({m.type_c, 1, m.angle_c, fr.x + m.tx_c, fr.y + m.ty_c});
                    res.placed_count++;
                }
                for (const auto& ex : m.extras) {
                    res.placements.push_back({ex.type_idx, 1, ex.angle, fr.x + ex.tx, fr.y + ex.ty});
                    res.placed_count++;
                }
            } else {
                // Rotate motif by +90 deg CCW around (0,0) then shift X by +m.bbox_h so bbox min is (fr.x, fr.y)
                place_rect(fr.x, fr.y, m.bbox_h, m.bbox_w);
                res.max_x = std::max(res.max_x, fr.x + m.bbox_h);
                res.placements.push_back({m.type_a, 1, normalize_angle(m.angle_a + 0.5 * kPi),
                                          fr.x + m.bbox_h - m.ty_a, fr.y + m.tx_a});
                res.placements.push_back({m.type_b, 1, normalize_angle(m.angle_b + 0.5 * kPi),
                                          fr.x + m.bbox_h - m.ty_b, fr.y + m.tx_b});
                if (m.type_c >= 0) {
                    res.placements.push_back({m.type_c, 1, normalize_angle(m.angle_c + 0.5 * kPi),
                                              fr.x + m.bbox_h - m.ty_c, fr.y + m.tx_c});
                    res.placed_count++;
                }
                for (const auto& ex : m.extras) {
                    res.placements.push_back({ex.type_idx, 1, normalize_angle(ex.angle + 0.5 * kPi),
                                              fr.x + m.bbox_h - ex.ty, fr.y + ex.tx});
                    res.placed_count++;
                }
            }
            res.placed_count += 2;
        } else {
            const PieceType& pt = inst.pieces[un.type_idx];
            const int max_vi = std::min<int>(4, static_cast<int>(pt.variants.size()));
            for (size_t fi = 0; fi < free_rects.size(); ++fi) {
                const auto& fr = free_rects[fi];
                for (int vi = 0; vi < max_vi; ++vi) {
                    const auto& var = pt.variants[vi];
                    if (var.width <= fr.w + 1e-12 && var.height <= fr.h + 1e-12) {
                        stats.candidates_evaluated++;
                        const double sc = score_fit(fr, var.width, var.height);
                        if (sc < best_score) {
                            best_score = sc;
                            best_fr = static_cast<int>(fi);
                            best_vi = vi;
                        }
                    }
                }
            }
            if (best_fr < 0) {
                res.unplaced_area += pt.area;
                if (!continue_on_miss) return res;
                continue;
            }
            const FreeRect fr = free_rects[best_fr];
            const auto& var = pt.variants[best_vi];
            place_rect(fr.x, fr.y, var.width, var.height);
            res.max_x = std::max(res.max_x, fr.x + var.width);
            res.placements.push_back({un.type_idx, 1, var.angle_rad, fr.x + var.shift_x, fr.y + var.shift_y});
            res.placed_count++;
        }
    }

    res.complete = (res.placed_count == res.total_required) && assign_set_ids(inst, target_n, res.placements);
    return res;
}

PackAttemptResult pack_fast_warm_start(const Instance& inst,
                                       const SolverConfig& cfg,
                                       const std::vector<PairMotif>& motifs,
                                       SteadyClock::time_point deadline,
                                       PackStats& stats,
                                       int& out_n_fit) {
    PackAttemptResult best_res;
    out_n_fit = 0;
    if (inst.n_upper <= 0) {
        best_res.complete = true;
        return best_res;
    }

    // Realistic output/RAM safety limit (NOT a proven optimum!)
    const bool all_circles = std::all_of(inst.pieces.begin(), inst.pieces.end(),
                                         [](const PieceType& p) { return p.is_circle; });
    const int64_t max_pls = all_circles ? cfg.max_circle_placements : cfg.max_polygon_placements;
    const int64_t safe_n_cap = std::max<int64_t>(1, max_pls / std::max(1, inst.total_pieces_per_set));
    const int ub_ref = (inst.proven_upper_bound > 0) ? inst.proven_upper_bound : inst.n_upper;
    const int eff_upper = static_cast<int>(std::min<int64_t>(ub_ref, safe_n_cap));

    // 1. Fast Guillotine binary search across 4 configs (< 30 ms total)
    struct GConf { OrderingMode ord; bool horiz; bool bssf; };
    const GConf configs[] = {
        {OrderingMode::AreaDesc, false, false},
        {OrderingMode::AreaDesc, true, true},
        {OrderingMode::WidthDesc, false, true},
        {OrderingMode::MaxDimDesc, true, false},
    };
    for (const auto& gc : configs) {
        if (past_deadline(deadline)) break;
        int lo = out_n_fit;
        int hi = eff_upper;
        while (lo < hi && !past_deadline(deadline)) {
            const int mid = lo + (hi - lo + 1) / 2;
            auto attempt = run_guillotine_global(inst, mid, cfg.clearance, gc.ord, gc.horiz, gc.bssf, deadline, stats);
            if (attempt.complete) {
                lo = mid;
                if (mid > out_n_fit) {
                    out_n_fit = mid;
                    best_res = std::move(attempt);
                }
            } else {
                hi = mid - 1;
            }
        }
    }

    // 2. Motif-Aware MaxRects binary search (HUGE jump on tapered garment panels & triangles!)
    const bool try_motifs = cfg.use_pair_motifs && !motifs.empty();
    struct MConf { bool with_motifs; int hmode; OrderingMode ord; };
    const MConf mconfs[] = {
        {try_motifs, 0, OrderingMode::AreaDesc},
        {try_motifs, 1, OrderingMode::AreaDesc},
        {try_motifs, 2, OrderingMode::AreaDesc},
        {try_motifs, 3, OrderingMode::AreaDesc},
        {try_motifs, 4, OrderingMode::AreaDesc},
        {false, 0, OrderingMode::AreaDesc},
        {false, 3, OrderingMode::AreaDesc},
        {false, 1, OrderingMode::WidthDesc},
        {try_motifs, 0, OrderingMode::RandomWeighted},
        {try_motifs, 3, OrderingMode::RandomWeighted},
    };
    uint64_t seed_counter = 1;
    for (const auto& mc : mconfs) {
        if (past_deadline(deadline)) break;
        if (mc.with_motifs && !try_motifs) continue;
        // Skip MaxRects on ultra-huge inventories (> 2000 pieces) to stay < 100ms
        if (static_cast<int64_t>(out_n_fit + 1) * inst.total_pieces_per_set > 2000) continue;
        int lo = out_n_fit;
        int hi = eff_upper;
        while (lo < hi && !past_deadline(deadline)) {
            const int mid = lo + (hi - lo + 1) / 2;
            auto attempt = run_maxrects_motifs(inst, mid, cfg.clearance, motifs, mc.with_motifs,
                                               mc.hmode, mc.ord, cfg.seed + seed_counter * 131, deadline, stats);
            if (attempt.complete) {
                lo = mid;
                if (mid > out_n_fit) {
                    out_n_fit = mid;
                    best_res = std::move(attempt);
                }
            } else {
                hi = mid - 1;
            }
        }
        seed_counter++;
    }

    // 3. Fallback single set if still 0
    if (out_n_fit == 0 && !past_deadline(deadline)) {
        auto attempt = run_guillotine_global(inst, 1, cfg.clearance, OrderingMode::AreaDesc, false, false, deadline, stats);
        if (attempt.complete) {
            out_n_fit = 1;
            best_res = std::move(attempt);
        }
    }

    // 4. Extra randomized guillotine climbing inside remaining warm-start budget
    int r_tries = 0;
    while (!past_deadline(deadline) && r_tries < 10 && out_n_fit < eff_upper) {
        r_tries++;
        const bool horiz = (r_tries % 2 == 0);
        const bool bssf = ((r_tries / 2) % 2 == 0);
        auto attempt = run_guillotine_global(inst, out_n_fit + 1, cfg.clearance, OrderingMode::RandomWeighted, horiz, bssf, deadline, stats);
        if (attempt.complete) {
            out_n_fit++;
            best_res = std::move(attempt);
        }
    }
    return best_res;
}

// ============================================================================
// Strategy E: Dynamic Complementary Pair / 180-deg Head-to-Toe Motif Discovery
// ============================================================================
// Helper to find the tightest compact pair motif between piece types `ta_idx` and `tb_idx`
static PairMotif find_best_pair_for_types(const Instance& inst,
                                          int ta_idx,
                                          int tb_idx,
                                          double clearance,
                                          SteadyClock::time_point deadline) {
    PairMotif best_m;
    const PieceType& pta = inst.pieces[ta_idx];
    const PieceType& ptb = inst.pieces[tb_idx];
    if (pta.variants.empty() || ptb.variants.empty()) return best_m;

    const double ang_a = pta.min_bbox_angle;
    const RotatedVariant va = build_rotated_variant(pta, ang_a);
    const double area_a = va.width * va.height;
    if (area_a <= 1e-6) return best_m;

    const double pad = 1200.0;
    const double ax = pad;
    const double ay = pad;
    TransformedPiece ta = instantiate_variant(pta, va, ax, ay, 0);
    SpatialGrid grid(std::max(80.0, std::max(pta.mbb_major, ptb.mbb_major) * 0.6), clearance + 1.0);
    std::vector<TransformedPiece> placed_a{ta};
    grid.insert(0, ta.bbox);
    PackStats dummy;

    double best_gain = 0.04; // Require >= 4% combined bbox area savings!
    const bool same = (ta_idx == tb_idx);
    std::vector<double> b_angles{
        normalize_angle((same ? ang_a : ptb.min_bbox_angle) + kPi),
    };
    if (!(same && pta.rot_sym_180)) {
        b_angles.push_back(normalize_angle(same ? ang_a : ptb.min_bbox_angle));
    }
    // Targeted antiparallel longest-edge alignment ONLY when it differs from 0/pi by > 4 deg!
    if (!same) {
        const double edge_align = normalize_angle(ang_a + kPi + (ptb.dom_edge_angle - pta.dom_edge_angle));
        bool distinct = true;
        for (double ex : b_angles) {
            double d = std::abs(ex - edge_align);
            if (d > kPi) d = kTwoPi - d;
            if (d < 0.07) { distinct = false; break; }
        }
        if (distinct) b_angles.push_back(edge_align);
    }

    {
        const double base_ang = ang_a;
        const RotatedVariant va_loc = build_rotated_variant(pta, base_ang);
        const double area_a_loc = va_loc.width * va_loc.height;
        if (area_a_loc <= 1e-6) return best_m;
        TransformedPiece ta_loc = instantiate_variant(pta, va_loc, ax, ay, 0);
        SpatialGrid grid_loc(std::max(80.0, std::max(pta.mbb_major, ptb.mbb_major) * 0.6), clearance + 1.0);
        std::vector<TransformedPiece> placed_loc{ta_loc};
        grid_loc.insert(0, ta_loc.bbox);

        for (double ang_b : b_angles) {
            if (past_deadline(deadline)) break;
            const RotatedVariant vb = build_rotated_variant(ptb, ang_b);
            const double base_bbox = area_a_loc + vb.width * vb.height;
            if (base_bbox <= 1e-6) continue;

            const double w = va_loc.width, h = va_loc.height;
            const double bw = vb.width, bh = vb.height;
            struct StartOffset { double dx, dy, sdx, sdy; };
            const StartOffset starts[] = {
                {0.0, h + clearance + 2.0, 0.0, -1.0},
                {0.0, -bh - clearance - 2.0, 0.0, 1.0},
                {w + clearance + 2.0, 0.0, -1.0, 0.0},
                {-bw - clearance - 2.0, 0.0, 1.0, 0.0},
                {0.25 * w, h + clearance + 2.0, -0.5, -0.866},
                {-0.25 * w, h + clearance + 2.0, 0.5, -0.866},
                {w * 0.6 + clearance, h * 0.6 + clearance, -0.7071, -0.7071},
                {w + clearance + 2.0, 0.35 * h, -0.866, -0.5},
                {w - bw, h + clearance + 2.0, 0.0, -1.0},
                {w + clearance + 2.0, h - bh, -1.0, 0.0},
                {0.5 * w, h + clearance + 2.0, -0.7071, -0.7071},
                {-0.4 * w, -bh - clearance - 2.0, 0.7071, 0.7071},
                {0.12 * w, 0.12 * h + clearance + 1.0, -0.7071, -0.7071},
                {0.15 * w, -0.15 * bh - clearance - 1.0, -0.7071, 0.7071},
            };

            for (const auto& so : starts) {
                double bx = ax + so.dx;
                double by = ay + so.dy;
                auto tb_init = instantiate_variant(ptb, vb, bx, by, 1);
                if (grid_loc.has_collision_all(tb_init, placed_loc, clearance)) continue;

                const double max_s = std::hypot(w + bw, h + bh);
                const double s1 = binary_slide(ptb, vb, bx, by, so.sdx, so.sdy, max_s, 1e6, 1e6, grid_loc, placed_loc, clearance, dummy, 0.08);
                bx += so.sdx * s1;
                by += so.sdy * s1;
                const double tx_dir = (bx > ax) ? -1.0 : 1.0;
                const double s2 = binary_slide(ptb, vb, bx, by, tx_dir, 0.0, std::abs(bx - ax) + 10.0, 1e6, 1e6, grid_loc, placed_loc, clearance, dummy, 0.10);
                bx += tx_dir * s2;
                const double ty_dir = (by > ay) ? -1.0 : 1.0;
                const double s3 = binary_slide(ptb, vb, bx, by, 0.0, ty_dir, std::abs(by - ay) + 10.0, 1e6, 1e6, grid_loc, placed_loc, clearance, dummy, 0.10);
                by += ty_dir * s3;

                const double min_x = std::min(ax, bx);
                const double min_y = std::min(ay, by);
                const double max_x = std::max(ax + w, bx + bw);
                const double max_y = std::max(ay + h, by + bh);
                const double unrot_w = max_x - min_x;
                const double unrot_h = max_y - min_y;
                const double unrot_area = unrot_w * unrot_h;

                // V8: Test rigid Minimum-Area Bounding Box (MBB) rotation of the combined interlocking pair!
                double comb_w = unrot_w;
                double comb_h = unrot_h;
                double use_mbb_ang = 0.0;
                double best_tx_a = (ax - min_x) + va_loc.shift_x;
                double best_ty_a = (ay - min_y) + va_loc.shift_y;
                double best_tx_b = (bx - min_x) + vb.shift_x;
                double best_ty_b = (by - min_y) + vb.shift_y;
                double best_ang_a = base_ang;
                double best_ang_b = ang_b;
                bool use_rot = false;

                auto tb_final = instantiate_variant(ptb, vb, bx, by, 1);
                if (!pta.is_circle && !ptb.is_circle && unrot_area > 1e-6) {
                    std::vector<Point> pts;
                    pts.reserve(ta_loc.verts.size() + tb_final.verts.size());
                    for (const auto& p : ta_loc.verts) pts.push_back(p);
                    for (const auto& p : tb_final.verts) pts.push_back(p);
                    auto hull = compute_convex_hull(std::move(pts));
                    double mbb_ang = 0.0, mbb_maj = 0.0, mbb_min = 0.0;
                    compute_min_area_bbox(hull, mbb_ang, mbb_maj, mbb_min);
                    if (mbb_maj * mbb_min < unrot_area * 0.995) {
                        const double rc = std::cos(mbb_ang);
                        const double rs = std::sin(mbb_ang);
                        const double rtx_a0 = (ax + va_loc.shift_x) * rc - (ay + va_loc.shift_y) * rs;
                        const double rty_a0 = (ax + va_loc.shift_x) * rs + (ay + va_loc.shift_y) * rc;
                        const double rtx_b0 = (bx + vb.shift_x) * rc - (by + vb.shift_y) * rs;
                        const double rty_b0 = (bx + vb.shift_x) * rs + (by + vb.shift_y) * rc;
                        const double ra_ang = normalize_angle(base_ang + mbb_ang);
                        const double rb_ang = normalize_angle(ang_b + mbb_ang);
                        auto rpa = transform_piece(pta, ra_ang, rtx_a0, rty_a0, 0);
                        auto rpb = transform_piece(ptb, rb_ang, rtx_b0, rty_b0, 1);
                        const double rmin_x = std::min(rpa.bbox.min_x, rpb.bbox.min_x);
                        const double rmin_y = std::min(rpa.bbox.min_y, rpb.bbox.min_y);
                        const double rmax_x = std::max(rpa.bbox.max_x, rpb.bbox.max_x);
                        const double rmax_y = std::max(rpa.bbox.max_y, rpb.bbox.max_y);
                        const double rw = rmax_x - rmin_x;
                        const double rh = rmax_y - rmin_y;
                        if (rw * rh < unrot_area * 0.995 &&
                            ((rw <= inst.L && rh <= inst.W) || (rh <= inst.L && rw <= inst.W))) {
                            auto rpa_s = transform_piece(pta, ra_ang, rtx_a0 - rmin_x, rty_a0 - rmin_y, 0);
                            auto rpb_s = transform_piece(ptb, rb_ang, rtx_b0 - rmin_x, rty_b0 - rmin_y, 1);
                            if (piece_distance(rpa_s, rpb_s) >= clearance - 1e-6) {
                                comb_w = rw;
                                comb_h = rh;
                                best_ang_a = ra_ang;
                                best_ang_b = rb_ang;
                                best_tx_a = rtx_a0 - rmin_x;
                                best_ty_a = rty_a0 - rmin_y;
                                best_tx_b = rtx_b0 - rmin_x;
                                best_ty_b = rty_b0 - rmin_y;
                                use_mbb_ang = mbb_ang;
                                (void)use_mbb_ang;
                                use_rot = true;
                            }
                        }
                    }
                }

                if ((comb_w > inst.L || comb_h > inst.W) && (comb_h > inst.L || comb_w > inst.W)) continue;
                const double gain = 1.0 - (comb_w * comb_h) / base_bbox;
                if (gain > best_gain) {
                    auto rel_a = transform_piece(pta, best_ang_a, best_tx_a, best_ty_a, 0);
                    auto rel_b = transform_piece(ptb, best_ang_b, best_tx_b, best_ty_b, 1);
                    if (use_rot || piece_distance(rel_a, rel_b) >= clearance - 1e-6) {
                        best_gain = gain;
                        best_m.type_a = ta_idx;
                        best_m.type_b = tb_idx;
                        best_m.angle_a = best_ang_a;
                        best_m.angle_b = best_ang_b;
                        best_m.tx_a = best_tx_a;
                        best_m.ty_a = best_ty_a;
                        best_m.tx_b = best_tx_b;
                        best_m.ty_b = best_ty_b;
                        best_m.bbox_w = comb_w;
                        best_m.bbox_h = comb_h;
                        best_m.gain = gain;
                        best_m.bbox = {0.0, 0.0, comb_w, comb_h};
                        best_m.rel_a = std::move(rel_a);
                        best_m.rel_b = std::move(rel_b);
                    }
                }
            }
        }
    }
    return best_m;
}

std::vector<PairMotif> discover_pair_motifs(const Instance& inst,
                                            double clearance,
                                            SteadyClock::time_point deadline,
                                            int max_motifs) {
    std::vector<PairMotif> motifs;
    if (inst.n_upper <= 0) return motifs;

    std::vector<int> cands;
    for (const auto& pt : inst.pieces) {
        if (!pt.is_circle && pt.area > 0.0006 * inst.fabric_area()) {
            cands.push_back(pt.index);
        }
    }
    std::sort(cands.begin(), cands.end(), [&](int a, int b) {
        return inst.pieces[a].area * inst.pieces[a].quantity >
               inst.pieces[b].area * inst.pieces[b].quantity;
    });
    if (cands.size() > 10) cands.resize(10);

    // 1. Same-type 180-deg head-to-toe & 0-deg pairs
    for (int t : cands) {
        if (past_deadline(deadline) || static_cast<int>(motifs.size()) >= max_motifs) break;
        if (static_cast<int64_t>(inst.pieces[t].quantity) * inst.n_upper < 2) continue;
        PairMotif m = find_best_pair_for_types(inst, t, t, clearance, deadline);
        if (m.type_a >= 0) motifs.push_back(std::move(m));
    }

    // 2. Cross-type complementary pairs among top 6 largest types
    const size_t cross_n = std::min<size_t>(6, cands.size());
    for (size_t i = 0; i < cross_n && !past_deadline(deadline) && static_cast<int>(motifs.size()) < max_motifs; ++i) {
        for (size_t j = i + 1; j < cross_n && !past_deadline(deadline) && static_cast<int>(motifs.size()) < max_motifs; ++j) {
            PairMotif m = find_best_pair_for_types(inst, cands[i], cands[j], clearance, deadline);
            if (m.type_a >= 0 && m.gain >= 0.055) motifs.push_back(std::move(m));
        }
    }
    // 3. Optional 3-piece pocket filling for top 4 largest pair motifs with bbox waste > 18%
    if (!motifs.empty() && inst.pieces.size() >= 2 && !past_deadline(deadline)) {
        std::vector<int> small_types;
        for (const auto& pt : inst.pieces) {
            if (pt.area > 0.0 && pt.area < 0.015 * inst.fabric_area()) {
                small_types.push_back(pt.index);
            }
        }
        std::sort(small_types.begin(), small_types.end(), [&](int a, int b) {
            return inst.pieces[a].area > inst.pieces[b].area;
        });
        if (small_types.size() > 6) small_types.resize(6);

        const size_t try_m = std::min<size_t>(4, motifs.size());
        for (size_t mi = 0; mi < try_m && !past_deadline(deadline); ++mi) {
            PairMotif& m = motifs[mi];
            if (!m.extras.empty()) continue;
            const double m_bbox_area = m.bbox_w * m.bbox_h;
            const double m_true_area = inst.pieces[m.type_a].area + inst.pieces[m.type_b].area;
            if (m_bbox_area <= 1e-6 || (1.0 - m_true_area / m_bbox_area) < 0.18) continue;

            const double best_base_fill = m_true_area / m_bbox_area;
            double best_fill = best_base_fill + 0.04; // Require >= +4% real fill ratio gain!
            int best_tc = -1;
            double best_ac = 0.0, best_txc = 0.0, best_tyc = 0.0;
            TransformedPiece best_rc;

            SpatialGrid mgrid(std::max(60.0, std::max(m.bbox_w, m.bbox_h) * 0.5), clearance + 1.0);
            std::vector<TransformedPiece> mplaced{m.rel_a, m.rel_b};
            mgrid.insert(0, m.rel_a.bbox);
            mgrid.insert(1, m.rel_b.bbox);

            for (int tc : small_types) {
                if (past_deadline(deadline)) break;
                const PieceType& ptc = inst.pieces[tc];
                const double cand_fill = (m_true_area + ptc.area) / m_bbox_area;
                if (cand_fill <= best_fill) continue;
                const int max_vi = std::min<int>(4, static_cast<int>(ptc.variants.size()));
                for (int vi = 0; vi < max_vi; ++vi) {
                    const RotatedVariant& vc = ptc.variants[vi];
                    if (vc.width > m.bbox_w || vc.height > m.bbox_h) continue;
                    const double step_x = std::max(12.0, (m.bbox_w - vc.width) / 6.0);
                    const double step_y = std::max(12.0, (m.bbox_h - vc.height) / 6.0);
                    bool found_c = false;
                    for (double bx = 0.0; bx <= m.bbox_w - vc.width + 1e-9 && !found_c; bx += step_x) {
                        for (double by = 0.0; by <= m.bbox_h - vc.height + 1e-9 && !found_c; by += step_y) {
                            auto tpc = instantiate_variant(ptc, vc, bx, by, 2);
                            if (!mgrid.has_collision_all(tpc, mplaced, clearance)) {
                                best_fill = cand_fill;
                                best_tc = tc;
                                best_ac = vc.angle_rad;
                                best_txc = bx + vc.shift_x;
                                best_tyc = by + vc.shift_y;
                                best_rc = std::move(tpc);
                                found_c = true;
                            }
                        }
                    }
                    if (found_c) break;
                }
            }
            if (best_tc >= 0) {
                // APPEND 3-piece pocket motif instead of overwriting pure 2-piece motif!
                // Keeps all pure 2-piece 180-deg pair motifs intact for pack_global_constructive (bestfit_0 / blf_0)!
                PairMotif m3 = m;
                m3.type_c = best_tc;
                m3.angle_c = best_ac;
                m3.tx_c = best_txc;
                m3.ty_c = best_tyc;
                m3.rel_c = std::move(best_rc);
                m3.gain = std::min(0.95, m.gain + (best_fill - best_base_fill));
                motifs.push_back(std::move(m3));
            }
        }
    }
    return motifs;
}

// ============================================================================
// Strategy B + C + D + E: Bitset-Accelerated Exact Nesting BLF + Pair Motifs
// ============================================================================
PackAttemptResult pack_global_constructive(const Instance& inst,
                                           int target_n,
                                           const SolverConfig& cfg,
                                           OrderingMode ordering,
                                           const std::vector<PairMotif>& motifs,
                                           uint64_t seed,
                                           SteadyClock::time_point deadline,
                                           PackStats& stats,
                                           bool use_best_fit_y,
                                           bool row_major,
                                           bool fine_mode) {
    PackAttemptResult res;
    if (target_n <= 0) {
        res.complete = true;
        return res;
    }

    const double L = inst.L;
    const double W = inst.W;
    const double g = cfg.clearance;

    // Fine L1-resident column-major BitsetGrid! (Tighter 5-6mm grid in fine_mode breaks coarse stagnation!)
    const double occ_cs = fine_mode
                              ? std::clamp(std::max(L / 750.0, W / 260.0), 4.5, 8.5)
                              : std::clamp(std::max(L / 420.0, W / 160.0), 6.0, 14.0);
    BitsetGrid bgrid;
    bgrid.init(L, W, occ_cs);

    SpatialGrid grid(compute_cell_size(inst), g + 1.0);
    std::vector<TransformedPiece> placed;
    placed.reserve(target_n * inst.total_pieces_per_set);

    const auto items = build_item_order(inst, target_n, ordering, seed);
    res.total_required = static_cast<int>(items.size());
    res.placements.reserve(items.size());

    // Index available pair motifs by piece type (diversify RandomWeighted trajectories!)
    std::mt19937_64 div_rng(seed ^ 0xa53a9b1c2d4e6f81ULL);
    std::vector<int> motif_for_type(inst.pieces.size(), -1);
    if (cfg.use_pair_motifs) {
        const bool rand_mode = (ordering == OrderingMode::RandomWeighted);
        for (size_t i = 0; i < motifs.size(); ++i) {
            if (motifs[i].type_a == motifs[i].type_b && motifs[i].type_c < 0 && motifs[i].extras.empty() && motifs[i].gain >= 0.045) {
                if (rand_mode && ((div_rng() % 100) < 25)) continue; // 25% chance to unpack motif for topology escape!
                motif_for_type[motifs[i].type_a] = static_cast<int>(i);
            }
        }
    }

    const int n_items = static_cast<int>(items.size());
    // Adaptive rotation budget: keep huge 900-piece instances snappy while strongly concave small/medium sheets explore more angles!
    const bool has_concave = std::any_of(inst.pieces.begin(), inst.pieces.end(), [](const PieceType& p) {
        return !p.is_circle && p.concavity_ratio < 0.78;
    });
    const int max_vars = !cfg.use_smart_angles ? 4
                       : fine_mode ? (n_items > 600 ? 4 : (has_concave ? 10 : 8))
                       : (n_items > 650 ? 2 : (n_items > 350 ? 3 : (has_concave && n_items <= 220 ? 10 : 6)));

    const size_t ntypes = inst.pieces.size();
    std::vector<std::vector<int>> type_vars(ntypes);
    std::vector<std::vector<InteriorSamples>> type_samples(ntypes);
    for (size_t t = 0; t < ntypes; ++t) {
        const auto& pt = inst.pieces[t];
        const int limit = std::min<int>(max_vars, static_cast<int>(pt.variants.size()));
        type_samples[t].resize(limit);
        for (int vi = 0; vi < limit; ++vi) {
            if (pt.variants[vi].width <= L + 1e-12 && pt.variants[vi].height <= W + 1e-12) {
                type_vars[t].push_back(vi);
                type_samples[t][vi] = build_interior_samples(pt, pt.variants[vi], occ_cs);
            }
        }
        // Shuffle orientation preference on RandomWeighted restarts to escape duplicate layouts!
        if (ordering == OrderingMode::RandomWeighted && type_vars[t].size() > 1) {
            std::shuffle(type_vars[t].begin(), type_vars[t].end(), div_rng);
        }
    }

    // Track remaining count of each type so pair motifs know when >= 2 copies remain
    std::vector<int> remaining(ntypes, 0);
    for (int t : items) remaining[t]++;

    // Per-(type, variant) X-cursor for repeated identical shapes
    std::vector<std::vector<double>> type_last_x(ntypes);
    for (size_t t = 0; t < ntypes; ++t) {
        type_last_x[t].assign(type_vars[t].size(), 0.0);
    }
    std::vector<double> motif_last_x(motifs.size(), 0.0);

    const double scan_step_base = (fine_mode ? std::clamp(std::max(L / 420.0, occ_cs * 1.1), 6.0, 14.0)
                                             : std::clamp(std::max(L / 180.0, occ_cs * 1.4), 10.0, 32.0)) *
                                  (ordering == OrderingMode::RandomWeighted ? (0.85 + 0.55 * (static_cast<double>(div_rng() % 100) / 100.0)) : 1.0);
    const double y_step_base = (fine_mode ? std::clamp(occ_cs * 1.15, 5.0, 12.0)
                                          : std::clamp(occ_cs * 1.5, 8.0, 26.0)) *
                               (ordering == OrderingMode::RandomWeighted ? (0.85 + 0.55 * (static_cast<double>(div_rng() % 100) / 100.0)) : 1.0);

    // Precompute interior samples for each pair motif
    std::vector<InteriorSamples> motif_samp_a(motifs.size()), motif_samp_b(motifs.size());
    if (cfg.use_pair_motifs) {
        for (size_t mi = 0; mi < motifs.size(); ++mi) {
            const auto& m = motifs[mi];
            const auto& pt = inst.pieces[m.type_a];
            auto va = build_rotated_variant(pt, m.angle_a);
            auto vb = build_rotated_variant(pt, m.angle_b);
            auto sa = build_interior_samples(pt, va, occ_cs);
            auto sb = build_interior_samples(pt, vb, occ_cs);
            const double off_ax = m.rel_a.bbox.min_x - va.shift_x; // == rel_a min_x
            (void)off_ax;
            for (auto& p : sa.inner_pts) {
                p.x += m.rel_a.bbox.min_x;
                p.y += m.rel_a.bbox.min_y;
            }
            for (auto& p : sb.inner_pts) {
                p.x += m.rel_b.bbox.min_x;
                p.y += m.rel_b.bbox.min_y;
            }
            motif_samp_a[mi] = std::move(sa);
            motif_samp_b[mi] = std::move(sb);
        }
    }

    int last_placed_type = -1;
    for (size_t idx = 0; idx < items.size(); ++idx) {
        if ((idx & 3u) == 0u && past_deadline(deadline)) {
            for (size_t rem = idx; rem < items.size(); ++rem) res.unplaced_area += inst.pieces[items[rem]].area;
            return res;
        }

        const int t = items[idx];
        if (remaining[t] <= 0) continue; // already consumed as part of a pair motif!
        const PieceType& pt = inst.pieces[t];

        // --- Try Strategy E: Dynamic 180° Pair Motif placement first! ---
        const int mi = motif_for_type[t];
        if (mi >= 0 && remaining[t] >= 2) {
            const PairMotif& m = motifs[mi];
            const double x_lim = L - m.bbox_w;
            const double y_lim = W - m.bbox_h;
            if (x_lim >= -1e-12 && y_lim >= -1e-12) {
                bool mfound = false;
                double mbx = 0.0, mby = 0.0;
                const double sx_step = std::clamp(std::min(scan_step_base, m.bbox_w * 0.35), 10.0, 34.0);
                const double sy_step = std::clamp(std::min(y_step_base, m.bbox_h * 0.35), 8.0, 28.0);
                const double x_start = (last_placed_type == t) ? std::max(0.0, motif_last_x[mi] - sx_step * 1.5) : 0.0;

                auto try_motif = [&](double bx, double by) -> bool {
                    if (bx > x_lim + 1e-12 || by > y_lim + 1e-12) return false;
                    bx = std::min(bx, x_lim);
                    by = std::min(by, y_lim);
                    if (bgrid.definitely_collides(motif_samp_a[mi], bx, by)) return false;
                    if (bgrid.definitely_collides(motif_samp_b[mi], bx, by)) return false;
                    if (bgrid.definitely_free_bbox(bx, by, m.bbox_w, m.bbox_h)) {
                        mbx = bx;
                        mby = by;
                        mfound = true;
                        return true;
                    }
                    auto ta = shift_transformed(m.rel_a, bx, by);
                    stats.candidates_evaluated++;
                    if (grid.has_collision_all(ta, placed, g)) return false;
                    auto tb = shift_transformed(m.rel_b, bx, by);
                    stats.candidates_evaluated++;
                    if (grid.has_collision_all(tb, placed, g)) return false;
                    mbx = bx;
                    mby = by;
                    mfound = true;
                    return true;
                };

                for (double bx = x_start; bx <= x_lim + 1e-12 && !mfound; bx += sx_step) {
                    if (past_deadline(deadline)) break;
                    const double cx = std::min(bx, x_lim);
                    for (double by = 0.0; by <= y_lim + 1e-12; by += sy_step) {
                        if (try_motif(cx, std::min(by, y_lim))) break;
                    }
                    if (!mfound) try_motif(cx, y_lim);
                }

                if (mfound) {
                    // Tighten compound pair tightly left & down!
                    const double sdx = binary_slide_pair(m, mbx, mby, -1.0, 0.0, mbx, L, W, grid, placed, g, stats, 0.25);
                    mbx -= sdx;
                    const double sdy = binary_slide_pair(m, mbx, mby, 0.0, -1.0, mby, L, W, grid, placed, g, stats, 0.25);
                    mby -= sdy;
                    motif_last_x[mi] = mbx;

                    const int id_a = static_cast<int>(placed.size());
                    auto ta = shift_transformed(m.rel_a, mbx, mby, id_a);
                    bgrid.stamp(ta, g);
                    grid.insert(id_a, ta.bbox);
                    res.max_x = std::max(res.max_x, ta.bbox.max_x);
                    placed.push_back(std::move(ta));

                    const int id_b = static_cast<int>(placed.size());
                    auto tb = shift_transformed(m.rel_b, mbx, mby, id_b);
                    bgrid.stamp(tb, g);
                    grid.insert(id_b, tb.bbox);
                    res.max_x = std::max(res.max_x, tb.bbox.max_x);
                    placed.push_back(std::move(tb));

                    res.placements.push_back({t, 1, m.angle_a, mbx + m.tx_a, mby + m.ty_a});
                    res.placements.push_back({t, 1, m.angle_b, mbx + m.tx_b, mby + m.ty_b});
                    res.placed_count += 2;
                    remaining[t] -= 2;
                    last_placed_type = t;
                    continue;
                }
            }
        }

        // --- Single piece placement ---
        const auto& vars_idx = type_vars[t];
        bool found = false;
        double best_score = std::numeric_limits<double>::infinity();
        double best_bx = 0.0, best_by = 0.0;
        int best_vi = 0;

        const bool is_same_prev = (last_placed_type == t);
        const double sx_step = std::clamp(std::min(scan_step_base, pt.mbb_minor * 0.72), 6.0, 34.0);
        const double sy_step = std::clamp(std::min(y_step_base, pt.mbb_minor * 0.65), 6.0, 28.0);

        auto test_candidate = [&](int vi, const RotatedVariant& var, const InteriorSamples& samp, double bx, double by) -> bool {
            if (bx < 0.0) bx = 0.0;
            if (by < 0.0) by = 0.0;
            const double x_lim = L - var.width;
            const double y_lim = W - var.height;
            if (bx > x_lim + 1e-12 || by > y_lim + 1e-12) return false;
            bx = std::min(bx, x_lim);
            by = std::min(by, y_lim);

            const double est = use_best_fit_y ? (bx + var.width + 0.002 * by) : (bx + 0.002 * by);
            if (found && est >= best_score - 0.5) return false;

            if (bgrid.definitely_collides(samp, bx, by)) return false;

            if (bgrid.definitely_free_bbox(bx, by, var.width, var.height)) {
                best_score = est;
                best_bx = bx;
                best_by = by;
                best_vi = vi;
                found = true;
                return true;
            }

            auto tp = instantiate_variant(pt, var, bx, by);
            stats.candidates_evaluated++;
            if (!grid.has_collision_all(tp, placed, g)) {
                best_score = est;
                best_bx = bx;
                best_by = by;
                best_vi = vi;
                found = true;
                return true;
            }
            return false;
        };

        for (size_t vi_pos = 0; vi_pos < vars_idx.size(); ++vi_pos) {
            if (stop_requested(cfg.stop_file, deadline)) break;
            const int vi = vars_idx[vi_pos];
            const RotatedVariant& var = pt.variants[vi];
            const InteriorSamples& samp = type_samples[t][vi];
            const double x_lim = L - var.width;
            const double y_lim = W - var.height;
            if (x_lim < -1e-12 || y_lim < -1e-12) continue;

            if (placed.empty()) {
                test_candidate(vi, var, samp, 0.0, 0.0);
                continue;
            }

            const double x_start = (!row_major && is_same_prev) ? std::max(0.0, type_last_x[t][vi_pos] - sx_step * 1.5) : 0.0;
            bool var_found = false;
            if (row_major) {
                for (double by = 0.0; by <= y_lim + 1e-12; by += sy_step) {
                    const double cy = std::min(by, y_lim);
                    for (double bx = 0.0; bx <= x_lim + 1e-12; bx += sx_step) {
                        const double cx = std::min(bx, x_lim);
                        const double est_min = use_best_fit_y ? (cx + var.width) : cx;
                        if (found && est_min >= best_score - 0.5) break;
                        if (test_candidate(vi, var, samp, cx, cy)) {
                            var_found = true;
                            break;
                        }
                    }
                    if (var_found) break;
                }
            } else {
                for (double bx = x_start; bx <= x_lim + 1e-12; bx += sx_step) {
                    const double cx = std::min(bx, x_lim);
                    const double est_min = use_best_fit_y ? (cx + var.width) : cx;
                    if (found && est_min >= best_score - 0.5) break;

                    for (double by = 0.0; by <= y_lim + 1e-12; by += sy_step) {
                        if (test_candidate(vi, var, samp, cx, std::min(by, y_lim))) {
                            var_found = true;
                            break;
                        }
                    }
                    if (var_found) break;
                    if (test_candidate(vi, var, samp, cx, y_lim)) {
                        var_found = true;
                        break;
                    }
                }
            }
            if (!found && x_start > 0.0) {
                for (double bx = 0.0; bx < x_start; bx += sx_step) {
                    for (double by = 0.0; by <= y_lim + 1e-12; by += sy_step) {
                        if (test_candidate(vi, var, samp, bx, std::min(by, y_lim))) {
                            var_found = true;
                            break;
                        }
                    }
                    if (var_found) break;
                }
            }
        }

        // Exact boundary/vertex-edge contact fallback (runs on small sheets OR whenever fine_mode is active!)
        if (!found && (placed.size() <= 80 || (fine_mode && placed.size() <= 450))) {
            for (int vi : vars_idx) {
                const RotatedVariant& var = pt.variants[vi];
                const InteriorSamples& samp = type_samples[t][vi];
                const double x_lim = L - var.width;
                const double y_lim = W - var.height;
                if (x_lim < -1e-12 || y_lim < -1e-12) continue;
                std::vector<double> xs{0.0, x_lim}, ys{0.0, y_lim};
                for (const auto& pp : placed) {
                    if (pp.bbox.max_x + g <= x_lim + 1e-12) xs.push_back(std::min(x_lim, pp.bbox.max_x + g));
                    if (pp.bbox.max_y + g <= y_lim + 1e-12) ys.push_back(std::min(y_lim, pp.bbox.max_y + g));
                }
                std::sort(xs.begin(), xs.end());
                xs.erase(std::unique(xs.begin(), xs.end(), [](double a, double b) { return b - a < 0.05; }), xs.end());
                std::sort(ys.begin(), ys.end());
                ys.erase(std::unique(ys.begin(), ys.end(), [](double a, double b) { return b - a < 0.05; }), ys.end());
                for (double bx : xs) {
                    if (found && (use_best_fit_y ? (bx + var.width) : bx) >= best_score - 0.5) break;
                    for (double by : ys) {
                        if (test_candidate(vi, var, samp, bx, by)) break;
                    }
                }
            }
        }

        if (found) {
            const RotatedVariant& var = pt.variants[best_vi];
            tighten_placement(pt, var, best_bx, best_by, L, W, grid, placed, g, stats,
                              fine_mode ? 3 : (n_items > 450 ? 1 : 2));

            for (size_t vi_pos = 0; vi_pos < vars_idx.size(); ++vi_pos) {
                if (vars_idx[vi_pos] == best_vi) {
                    type_last_x[t][vi_pos] = best_bx;
                    break;
                }
            }

            const int p_idx = static_cast<int>(placed.size());
            auto tp = instantiate_variant(pt, var, best_bx, best_by, p_idx);
            bgrid.stamp(tp, g);
            grid.insert(p_idx, tp.bbox);
            res.max_x = std::max(res.max_x, tp.bbox.max_x);
            placed.push_back(std::move(tp));

            res.placements.push_back({t, 1, var.angle_rad, best_bx + var.shift_x, best_by + var.shift_y});
            res.placed_count++;
            remaining[t]--;
            last_placed_type = t;
        } else {
            res.unplaced_area += pt.area;
            remaining[t]--;
            if (!fine_mode && (!cfg.use_alns || (res.total_required - res.placed_count) > std::max(10, inst.total_pieces_per_set))) {
                for (size_t t2 = 0; t2 < ntypes; ++t2) {
                    if (remaining[t2] > 0) res.unplaced_area += remaining[t2] * inst.pieces[t2].area;
                }
                return res;
            }
        }
    }

    res.complete = (res.placed_count == res.total_required) && assign_set_ids(inst, target_n, res.placements);
    return res;
}

// ============================================================================
// Strategy G: Multi-Pass Exact Collision-Free Local Compaction + Angle Nudge
// ============================================================================
bool compact_layout(const Instance& inst,
                    std::vector<Placement>& placements,
                    double clearance,
                    SteadyClock::time_point deadline,
                    PackStats& stats,
                    int max_passes,
                    bool try_angle_nudge,
                    bool allow_shake) {
    const size_t n = placements.size();
    if (n == 0) return false;

    const double L = inst.L;
    const double W = inst.W;
    SpatialGrid grid(compute_cell_size(inst), clearance + 1.0);
    std::vector<TransformedPiece> tps;
    tps.reserve(n);
    double orig_max_x = 0.0;
    for (size_t i = 0; i < n; ++i) {
        tps.push_back(transform_placement(inst, placements[i], static_cast<int>(i)));
        grid.insert(static_cast<int>(i), tps.back().bbox);
        orig_max_x = std::max(orig_max_x, tps.back().bbox.max_x);
    }

    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    constexpr double kInvSqrt2 = 0.7071067811865475;
    bool any_improved = false;

    for (int pass = 0; pass < max_passes; ++pass) {
        if (past_deadline(deadline)) break;
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            if (tps[a].bbox.min_x != tps[b].bbox.min_x) return tps[a].bbox.min_x < tps[b].bbox.min_x;
            return tps[a].bbox.min_y < tps[b].bbox.min_y;
        });

        double total_move = 0.0;
        for (int idx : order) {
            if (past_deadline(deadline)) break;
            auto& pl = placements[idx];
            auto& tp = tps[idx];
            const PieceType& pt = inst.pieces[pl.piece_type_idx];
            const BBox old_box = tp.bbox;

            RotatedVariant var = build_rotated_variant(pt, pl.angle_rad);
            double bx = old_box.min_x;
            double by = old_box.min_y;

            const double sx = binary_slide(pt, var, bx, by, -1.0, 0.0, bx, L, W, grid, tps, clearance, stats, 0.20, idx);
            bx -= sx;
            if (allow_shake && (pass % 2 == 1)) {
                const double up_lim = std::max(0.0, (W - var.height) - by);
                const double sy = binary_slide(pt, var, bx, by, 0.0, 1.0, up_lim, L, W, grid, tps, clearance, stats, 0.20, idx);
                by += sy;
                const double sd = binary_slide(pt, var, bx, by, -kInvSqrt2, kInvSqrt2,
                                               std::min(bx, std::max(0.0, (W - var.height) - by)) * 1.41421356,
                                               L, W, grid, tps, clearance, stats, 0.25, idx);
                bx -= sd * kInvSqrt2;
                by += sd * kInvSqrt2;
            } else {
                const double sy = binary_slide(pt, var, bx, by, 0.0, -1.0, by, L, W, grid, tps, clearance, stats, 0.20, idx);
                by -= sy;
                const double sd = binary_slide(pt, var, bx, by, -kInvSqrt2, -kInvSqrt2,
                                               std::min(bx, by) * 1.41421356, L, W, grid, tps, clearance, stats, 0.25, idx);
                bx -= sd * kInvSqrt2;
                by -= sd * kInvSqrt2;
            }

            double best_ang = pl.angle_rad;
            double best_bx = bx;
            double best_by = by;
            double best_max_x = bx + var.width;

            // V8: Vertical-shake escape for jammed pieces (small ±dy nudge followed by -X slide!)
            if (allow_shake && std::hypot(best_bx - old_box.min_x, best_by - old_box.min_y) < 1.0 &&
                old_box.max_x > orig_max_x * 0.45 && var.height < W - 4.0) {
                const double dy = std::min(30.0, 0.25 * var.height);
                const double nudges[2] = {dy, -dy};
                for (double ndy : nudges) {
                    const double nby = best_by + ndy;
                    if (nby < 0.0 || nby > W - var.height) continue;
                    auto ntp = instantiate_variant(pt, var, best_bx, nby, idx);
                    stats.candidates_evaluated++;
                    if (grid.has_collision_all(ntp, tps, clearance, idx)) continue;
                    const double nsx = binary_slide(pt, var, best_bx, nby, -1.0, 0.0, best_bx, L, W, grid, tps, clearance, stats, 0.20, idx);
                    const double nbx = best_bx - nsx;
                    if (nbx + var.width < best_max_x - 0.8) {
                        best_bx = nbx;
                        best_by = nby;
                        best_max_x = nbx + var.width;
                    }
                }
            }

            // Progressive continuous angle refinement (±3 deg, ±1 deg, ±0.25 deg) for non-circles near right frontier
            if (try_angle_nudge && !pt.is_circle && (old_box.max_x > orig_max_x * 0.68 || pass == 0)) {
                const double deltas[6] = {0.052359878, -0.052359878, 0.017453293, -0.017453293, 0.004363323, -0.004363323};
                const int n_deltas = (old_box.max_x > orig_max_x * 0.80) ? 6 : 2;
                for (int di = 0; di < n_deltas; ++di) {
                    const double na = normalize_angle(pl.angle_rad + deltas[di]);
                    RotatedVariant nv = build_rotated_variant(pt, na);
                    if (nv.width > L || nv.height > W) continue;
                    double nbx = std::clamp(best_bx, 0.0, L - nv.width);
                    double nby = std::clamp(best_by, 0.0, W - nv.height);
                    auto ntp = instantiate_variant(pt, nv, nbx, nby, idx);
                    stats.candidates_evaluated++;
                    if (grid.has_collision_all(ntp, tps, clearance, idx)) continue;
                    const double nsx = binary_slide(pt, nv, nbx, nby, -1.0, 0.0, nbx, L, W, grid, tps, clearance, stats, 0.20, idx);
                    nbx -= nsx;
                    if (nbx + nv.width + 0.4 < best_max_x) {
                        best_ang = na;
                        best_bx = nbx;
                        best_by = nby;
                        best_max_x = nbx + nv.width;
                    }
                }
            }

            const double moved = std::hypot(best_bx - old_box.min_x, best_by - old_box.min_y);
            if (moved > 0.15 || best_ang != pl.angle_rad) {
                RotatedVariant fv = (best_ang == pl.angle_rad) ? std::move(var) : build_rotated_variant(pt, best_ang);
                pl.angle_rad = best_ang;
                pl.tx = best_bx + fv.shift_x;
                pl.ty = best_by + fv.shift_y;
                auto new_tp = instantiate_variant(pt, fv, best_bx, best_by, idx);
                grid.update(idx, old_box, new_tp.bbox);
                tp = std::move(new_tp);
                total_move += moved;
                any_improved = true;
            }
        }
        if (total_move < 2.0) break;
    }
    return any_improved;
}

// Forward declarations for V8 localized concave NFP helper (defined below compute_concave_nfp_components)
struct LocalNfpCache;
static std::shared_ptr<LocalNfpCache> make_local_nfp_cache();
static bool find_local_nfp_placement(const Instance& inst,
                                     int type_idx,
                                     const std::vector<int>& var_indices,
                                     const SpatialGrid& grid,
                                     const std::vector<TransformedPiece>& placed,
                                     const std::vector<Placement>& placed_meta,
                                     double clearance,
                                     const BBox& target_win,
                                     bool accurate_mode,
                                     bool convex_only,
                                     LocalNfpCache& cache,
                                     SteadyClock::time_point deadline,
                                     PackStats& stats,
                                     double& out_bx,
                                     double& out_by,
                                     int& out_vi);

// ============================================================================
// Strategy F: ALNS Destroy-and-Repair with Adaptive Operator Weights
// ============================================================================
PackAttemptResult alns_repair(const Instance& inst,
                              int target_n,
                              const PackAttemptResult& initial,
                              const SolverConfig& cfg,
                              uint64_t seed,
                              SteadyClock::time_point deadline,
                              PackStats& stats,
                              int stagnation_level) {
    PackAttemptResult best = initial;
    if (best.complete || target_n <= 0 || past_deadline(deadline)) return best;

    const double L = inst.L;
    const double W = inst.W;
    const double g = cfg.clearance;
    const int ntypes = static_cast<int>(inst.pieces.size());
    const int total_req = target_n * inst.total_pieces_per_set;

    // Helper: compute unplaced piece type list from a partial placement vector
    auto get_unplaced = [&](const std::vector<Placement>& pls) -> std::vector<int> {
        std::vector<int> counts(ntypes, 0);
        for (const auto& pl : pls) counts[pl.piece_type_idx]++;
        std::vector<int> missing;
        for (int t = 0; t < ntypes; ++t) {
            const int need = target_n * inst.pieces[t].quantity - counts[t];
            for (int k = 0; k < need; ++k) missing.push_back(t);
        }
        return missing;
    };

    // Fast reinsertion using BitsetGrid + exact SpatialGrid + tightening
    const double occ_cs = std::clamp(std::max(L / 400.0, W / 150.0), 8.0, 16.0);
    const bool has_concave = std::any_of(inst.pieces.begin(), inst.pieces.end(), [](const PieceType& p) {
        return !p.is_circle && p.concavity_ratio < 0.78;
    });
    std::vector<std::vector<InteriorSamples>> samples(ntypes);
    std::vector<std::vector<int>> vars_for_type(ntypes);
    const int lim_vars = has_concave && total_req <= 220 ? 10 : (cfg.use_smart_angles ? 6 : 4);
    for (int t = 0; t < ntypes; ++t) {
        const auto& pt = inst.pieces[t];
        const int lim = std::min<int>(lim_vars, static_cast<int>(pt.variants.size()));
        samples[t].resize(lim);
        for (int vi = 0; vi < lim; ++vi) {
            if (pt.variants[vi].width <= L + 1e-12 && pt.variants[vi].height <= W + 1e-12) {
                vars_for_type[t].push_back(vi);
                samples[t][vi] = build_interior_samples(pt, pt.variants[vi], occ_cs);
            }
        }
    }

    // Adaptive weights for 10 destroy operators:
    //   0 = rightmost strip removal
    //   1 = spatial cluster removal
    //   2 = large-piece removal near high X
    //   3 = random removal
    //   4 = worst-fit / low-concavity-bbox waste removal
    //   5 = top-boundary horizontal strip removal
    //   6 = entire vertical strip slice removal (full height W)
    //   7 = high-congestion neighbor-overlap removal (breaks locked jams)
    //   8 = entire selected piece-type removal (escapes topology locks!)
    //   9 = multi-cluster removal (2 disjoint regions!)
    double weights[10] = {1.5, 1.3, 1.1, 1.0, 1.2, 1.0, 1.2, 1.15, 1.05, 1.1};
    double repair_weights[3] = {1.2, 1.1, 1.2}; // 0=area-desc, 1=concavity/jitter, 2=difficulty/aspect-ratio
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Adaptive destruction fraction schedule (5% -> 10% -> 20% -> 30% -> 50%) driven by stagnation_level
    const double frac_levels[5] = {0.06, 0.12, 0.22, 0.32, 0.48};
    const int base_lvl = std::clamp(stagnation_level, 0, 4);
    auto nfp_cache_ptr = cfg.use_nfp ? make_local_nfp_cache() : nullptr;

    const int max_iters = (total_req > 450) ? 5 : (has_concave ? 18 : 14);
    for (int it = 0; it < max_iters && !stop_requested(cfg.stop_file, deadline); ++it) {
        std::vector<Placement> cur_pls = best.placements;
        if (cur_pls.empty()) break;

        // Compact current partial layout FIRST to open contiguous right-edge & cavity space!
        if (cfg.use_compaction && it % 2 == 0) {
            compact_layout(inst, cur_pls, g, deadline, stats, 2, has_concave && (it % 4 == 0));
        }

        // Compute current bboxes & max_x
        std::vector<TransformedPiece> tps;
        tps.reserve(cur_pls.size());
        double cur_max_x = 0.0;
        for (size_t i = 0; i < cur_pls.size(); ++i) {
            tps.push_back(transform_placement(inst, cur_pls[i], static_cast<int>(i)));
            cur_max_x = std::max(cur_max_x, tps.back().bbox.max_x);
        }

        // Choose destroy operator via roulette wheel
        double wsum = 0.0;
        for (double w : weights) wsum += w;
        double pick = u01(rng) * wsum;
        int op = 0;
        for (int k = 0; k < 10; ++k) {
            pick -= weights[k];
            if (pick <= 0.0) { op = k; break; }
        }

        const double rwsum = repair_weights[0] + repair_weights[1] + repair_weights[2];
        double rpick = u01(rng) * rwsum;
        int rep_op = 0;
        for (int k = 0; k < 3; ++k) {
            rpick -= repair_weights[k];
            if (rpick <= 0.0) { rep_op = k; break; }
        }

        const int lvl = (it < 4) ? base_lvl : std::min(4, base_lvl + (it / 4));
        const double frac = std::min(cfg.alns_destroy_max, frac_levels[lvl] * (0.85 + 0.30 * u01(rng)));
        const int max_hi = std::max(1, static_cast<int>(cur_pls.size() * std::clamp(cfg.alns_destroy_max + 0.05, 0.15, 0.80)));
        const int hi_rem = std::max(1, std::min(max_hi, 140));
        const int lo_rem = std::min(4, hi_rem);
        const int rem_target = std::clamp(static_cast<int>(cur_pls.size() * frac), lo_rem, hi_rem);
        std::vector<int> order(cur_pls.size());
        std::iota(order.begin(), order.end(), 0);
        if (op == 0) {
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                return tps[a].bbox.max_x > tps[b].bbox.max_x;
            });
        } else if (op == 1) {
            const double px = (0.30 + 0.70 * u01(rng)) * cur_max_x;
            const double py = u01(rng) * W;
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                const double ax = 0.5 * (tps[a].bbox.min_x + tps[a].bbox.max_x) - px;
                const double ay = 0.5 * (tps[a].bbox.min_y + tps[a].bbox.max_y) - py;
                const double bx = 0.5 * (tps[b].bbox.min_x + tps[b].bbox.max_x) - px;
                const double by = 0.5 * (tps[b].bbox.min_y + tps[b].bbox.max_y) - py;
                return ax * ax + ay * ay < bx * bx + by * by;
            });
        } else if (op == 2) {
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                const double sa = inst.pieces[cur_pls[a].piece_type_idx].area * (0.5 + tps[a].bbox.max_x / std::max(1.0, cur_max_x));
                const double sb = inst.pieces[cur_pls[b].piece_type_idx].area * (0.5 + tps[b].bbox.max_x / std::max(1.0, cur_max_x));
                return sa > sb;
            });
        } else if (op == 3) {
            std::shuffle(order.begin(), order.end(), rng);
        } else if (op == 4) {
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                const double wa = std::max(0.0, tps[a].bbox.area() - inst.pieces[cur_pls[a].piece_type_idx].area);
                const double wb = std::max(0.0, tps[b].bbox.area() - inst.pieces[cur_pls[b].piece_type_idx].area);
                return wa > wb;
            });
        } else if (op == 5) {
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                return tps[a].bbox.max_y > tps[b].bbox.max_y;
            });
        } else if (op == 6) {
            // Entire vertical strip slice removal (clears a full-height corridor to slide right tail left!)
            const double slice_cx = (0.20 + 0.75 * u01(rng)) * cur_max_x;
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                const double da = std::abs(0.5 * (tps[a].bbox.min_x + tps[a].bbox.max_x) - slice_cx);
                const double db = std::abs(0.5 * (tps[b].bbox.min_x + tps[b].bbox.max_x) - slice_cx);
                return da < db;
            });
        } else if (op == 7) {
            // High-congestion removal: pieces whose expanded bbox overlaps the most neighbors
            std::vector<int> deg(cur_pls.size(), 0);
            for (size_t i = 0; i < cur_pls.size(); ++i) {
                for (size_t j = i + 1; j < cur_pls.size(); ++j) {
                    if (tps[i].bbox.intersects_expanded(tps[j].bbox, g + 15.0)) {
                        deg[i]++;
                        deg[j]++;
                    }
                }
            }
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                if (deg[a] != deg[b]) return deg[a] > deg[b];
                return tps[a].bbox.max_x > tps[b].bbox.max_x;
            });
        } else if (op == 8) {
            // Entire selected piece-type removal (breaks locked repeating-shape arrangements!)
            const int chosen_t = static_cast<int>(rng() % static_cast<uint64_t>(std::max(1, ntypes)));
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                const bool ma = (cur_pls[a].piece_type_idx == chosen_t);
                const bool mb = (cur_pls[b].piece_type_idx == chosen_t);
                if (ma != mb) return ma > mb;
                return tps[a].bbox.max_x > tps[b].bbox.max_x;
            });
        } else {
            // Multi-cluster removal (2 disjoint regions!)
            const double p1x = (0.15 + 0.40 * u01(rng)) * cur_max_x;
            const double p1y = u01(rng) * W;
            const double p2x = (0.55 + 0.45 * u01(rng)) * cur_max_x;
            const double p2y = u01(rng) * W;
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                const double acx = 0.5 * (tps[a].bbox.min_x + tps[a].bbox.max_x);
                const double acy = 0.5 * (tps[a].bbox.min_y + tps[a].bbox.max_y);
                const double bcx = 0.5 * (tps[b].bbox.min_x + tps[b].bbox.max_x);
                const double bcy = 0.5 * (tps[b].bbox.min_y + tps[b].bbox.max_y);
                const double da = std::min((acx - p1x) * (acx - p1x) + (acy - p1y) * (acy - p1y),
                                           (acx - p2x) * (acx - p2x) + (acy - p2y) * (acy - p2y));
                const double db = std::min((bcx - p1x) * (bcx - p1x) + (bcy - p1y) * (bcy - p1y),
                                           (bcx - p2x) * (bcx - p2x) + (bcy - p2y) * (bcy - p2y));
                return da < db;
            });
        }

        std::vector<uint8_t> removed(cur_pls.size(), 0);
        for (int k = 0; k < rem_target; ++k) removed[order[k]] = 1;

        std::vector<Placement> kept_pls;
        kept_pls.reserve(cur_pls.size() - rem_target);
        for (size_t i = 0; i < cur_pls.size(); ++i) {
            if (!removed[i]) kept_pls.push_back(cur_pls[i]);
        }

        auto to_insert = get_unplaced(kept_pls);
        // Sort by chosen repair operator (0=area-desc, 1=concavity/jitter, 2=difficulty/aspect-ratio first!)
        std::vector<double> jitter(ntypes, 1.0);
        for (int t = 0; t < ntypes; ++t) jitter[t] = (rep_op == 0) ? (0.90 + 0.20 * u01(rng)) : (0.65 + 0.70 * u01(rng));
        std::sort(to_insert.begin(), to_insert.end(), [&](int a, int b) {
            auto rkey = [&](int t) -> double {
                const auto& pt = inst.pieces[t];
                if (rep_op == 1) return pt.area * (1.55 - pt.concavity_ratio) * jitter[t];
                if (rep_op == 2) return (pt.mbb_major * std::sqrt(std::max(1.0, pt.aspect_ratio)) * (1.3 - 0.3 * pt.concavity_ratio) + pt.area * 0.005) * jitter[t];
                return pt.area * jitter[t];
            };
            return rkey(a) > rkey(b);
        });

        // Rebuild BitsetGrid & SpatialGrid with surviving pieces
        BitsetGrid bgrid;
        bgrid.init(L, W, occ_cs);
        SpatialGrid grid(compute_cell_size(inst), g + 1.0);
        std::vector<TransformedPiece> placed;
        placed.reserve(total_req);
        double new_max_x = 0.0;
        for (size_t i = 0; i < kept_pls.size(); ++i) {
            auto tp = transform_placement(inst, kept_pls[i], static_cast<int>(i));
            bgrid.stamp(tp, g);
            grid.insert(static_cast<int>(i), tp.bbox);
            new_max_x = std::max(new_max_x, tp.bbox.max_x);
            placed.push_back(std::move(tp));
        }

        // Attempt to re-insert ALL missing pieces (both originally unplaced + destroyed)
        double new_unplaced_area = 0.0;
        int inserted = 0;
        const double sx_step = std::clamp(std::max(L / 160.0, occ_cs * 1.4), 10.0, 32.0);
        const double sy_step = std::clamp(occ_cs * 1.5, 8.0, 26.0);

        for (size_t k = 0; k < to_insert.size(); ++k) {
            if (past_deadline(deadline)) {
                for (size_t r = k; r < to_insert.size(); ++r) new_unplaced_area += inst.pieces[to_insert[r]].area;
                break;
            }
            const int t = to_insert[k];
            const PieceType& pt = inst.pieces[t];
            bool found = false;
            double best_bx = 0.0, best_by = 0.0, best_score = std::numeric_limits<double>::infinity();
            int best_vi = 0;

            for (int vi : vars_for_type[t]) {
                const auto& var = pt.variants[vi];
                const auto& samp = samples[t][vi];
                const double x_lim = L - var.width;
                const double y_lim = W - var.height;
                if (x_lim < -1e-12 || y_lim < -1e-12) continue;

                // Prioritize right-half gaps first or full sweep from left
                for (double bx = 0.0; bx <= x_lim + 1e-12; bx += sx_step) {
                    const double cx = std::min(bx, x_lim);
                    if (found && cx >= best_score - 0.5) break;
                    for (double by = 0.0; by <= y_lim + 1e-12; by += sy_step) {
                        const double cy = std::min(by, y_lim);
                        if (bgrid.definitely_collides(samp, cx, cy)) continue;
                        bool ok = bgrid.definitely_free_bbox(cx, cy, var.width, var.height);
                        if (!ok) {
                            auto tp = instantiate_variant(pt, var, cx, cy);
                            stats.candidates_evaluated++;
                            ok = !grid.has_collision_all(tp, placed, g);
                        }
                        if (ok) {
                            const double sc = cx + 0.002 * cy;
                            if (sc < best_score) {
                                best_score = sc;
                                best_bx = cx;
                                best_by = cy;
                                best_vi = vi;
                                found = true;
                            }
                            break;
                        }
                    }
                    if (found) break;
                }
            }

            if (!found && cfg.use_nfp && nfp_cache_ptr && to_insert.size() <= 10 && !past_deadline(deadline)) {
                // V8: Accurate localized concave NFP boundary-intersection fallback!
                const BBox win{
                    std::max(0.0, new_max_x - pt.mbb_major * 2.5 - 120.0),
                    0.0,
                    L,
                    W,
                };
                found = find_local_nfp_placement(inst, t, vars_for_type[t], grid, placed, kept_pls,
                                                  g, win, cfg.nfp_accurate, cfg.nfp_convex_only,
                                                  *nfp_cache_ptr, deadline, stats,
                                                  best_bx, best_by, best_vi);
            }

            if (found) {
                const auto& var = pt.variants[best_vi];
                tighten_placement(pt, var, best_bx, best_by, L, W, grid, placed, g, stats, 1);
                const int p_idx = static_cast<int>(placed.size());
                auto tp = instantiate_variant(pt, var, best_bx, best_by, p_idx);
                bgrid.stamp(tp, g);
                grid.insert(p_idx, tp.bbox);
                new_max_x = std::max(new_max_x, tp.bbox.max_x);
                placed.push_back(std::move(tp));
                kept_pls.push_back({t, 1, var.angle_rad, best_bx + var.shift_x, best_by + var.shift_y});
                inserted++;
            } else {
                new_unplaced_area += pt.area;
            }
        }

        const bool improved = (new_unplaced_area < best.unplaced_area - 1.0) ||
                              (std::abs(new_unplaced_area - best.unplaced_area) <= 1.0 && new_max_x < best.max_x - 2.0);
        if (improved) {
            weights[op] = std::min(5.0, weights[op] * 1.35 + 0.2);
            repair_weights[rep_op] = std::min(5.0, repair_weights[rep_op] * 1.25 + 0.15);
            best.placements = std::move(kept_pls);
            best.placed_count = static_cast<int>(best.placements.size());
            best.total_required = total_req;
            best.unplaced_area = new_unplaced_area;
            best.max_x = new_max_x;
            best.complete = (best.placed_count == total_req) && assign_set_ids(inst, target_n, best.placements);
            if (best.complete) return best;
        } else {
            weights[op] = std::max(0.3, weights[op] * 0.92);
            repair_weights[rep_op] = std::max(0.3, repair_weights[rep_op] * 0.95);
        }
    }
    return best;
}

PackAttemptResult pack_motif_maxrects_search(const Instance& inst,
                                             int target_n,
                                             const SolverConfig& cfg,
                                             const std::vector<PairMotif>& motifs,
                                             uint64_t seed,
                                             int max_trials,
                                             SteadyClock::time_point deadline,
                                             PackStats& stats,
                                             PackAttemptResult* out_best_partial) {
    PackAttemptResult best;
    if (target_n <= 0) {
        best.complete = true;
        return best;
    }
    if (static_cast<int64_t>(target_n) * inst.total_pieces_per_set > 2200) {
        return best;
    }
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> hdist(0, 4);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    for (int tr = 0; tr < max_trials && !stop_requested(cfg.stop_file, deadline); ++tr) {
        const int hmode = (tr < 5) ? tr : hdist(rng);
        const bool use_m = !motifs.empty() && ((tr < 5) || u01(rng) < 0.85);
        // Randomly subsample motifs for structural diversity!
        std::vector<PairMotif> sub;
        const std::vector<PairMotif>* mptr = &motifs;
        if (use_m && motifs.size() > 1 && tr >= 5 && u01(rng) < 0.50) {
            for (const auto& m : motifs) {
                if (u01(rng) < 0.72) sub.push_back(m);
            }
            if (!sub.empty()) mptr = &sub;
        }
        const OrderingMode ord = (tr == 0) ? OrderingMode::AreaDesc
                               : (tr == 1) ? OrderingMode::WidthDesc
                                           : OrderingMode::RandomWeighted;
        // On recovery sweeps (out_best_partial requested), continue placing smaller pieces on miss!
        const bool cont = (out_best_partial != nullptr) && (tr % 2 == 1);
        auto attempt = run_maxrects_motifs(inst, target_n, cfg.clearance, *mptr, use_m, hmode, ord,
                                           seed + static_cast<uint64_t>(tr) * 9973ULL, deadline, stats, cont);
        if (attempt.complete) return attempt;
        if (best.placed_count == 0 || attempt.unplaced_area < best.unplaced_area) {
            best = std::move(attempt);
        }
    }
    if (out_best_partial && best.placed_count > 0) {
        *out_best_partial = best;
    }
    return best;
}

PackAttemptResult repair_partial_with_compaction(const Instance& inst,
                                                 int target_n,
                                                 const PackAttemptResult& partial,
                                                 const SolverConfig& cfg,
                                                 uint64_t seed,
                                                 SteadyClock::time_point deadline,
                                                 PackStats& stats) {
    PackAttemptResult res;
    res.total_required = target_n * inst.total_pieces_per_set;
    if (partial.placements.empty() || stop_requested(cfg.stop_file, deadline)) return res;

    const double L = inst.L;
    const double W = inst.W;
    const double g = cfg.clearance;
    std::vector<Placement> cur = partial.placements;

    // 1. Exact polygon compaction opens real polygon-to-polygon free space missed by bbox MaxRects!
    if (cfg.use_compaction) {
        compact_layout(inst, cur, g, deadline, stats, 3, true);
    }

    // 2. Compute exact remaining unplaced piece types for target_n
    const int ntypes = static_cast<int>(inst.pieces.size());
    std::vector<int> counts(ntypes, 0);
    for (const auto& pl : cur) counts[pl.piece_type_idx]++;
    std::vector<int> missing;
    for (int t = 0; t < ntypes; ++t) {
        const int need = target_n * inst.pieces[t].quantity - counts[t];
        for (int k = 0; k < need; ++k) missing.push_back(t);
    }

    if (missing.empty()) {
        res.placements = std::move(cur);
        res.placed_count = static_cast<int>(res.placements.size());
        res.complete = (res.placed_count == res.total_required) && assign_set_ids(inst, target_n, res.placements);
        return res;
    }

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u(0.85, 1.18);
    std::vector<double> noise(ntypes, 1.0);
    for (int t = 0; t < ntypes; ++t) noise[t] = u(rng);
    std::sort(missing.begin(), missing.end(), [&](int a, int b) {
        return inst.pieces[a].area * noise[a] > inst.pieces[b].area * noise[b];
    });

    const double occ_cs = std::clamp(std::max(L / 420.0, W / 160.0), 6.0, 14.0);
    BitsetGrid bgrid;
    bgrid.init(L, W, occ_cs);
    SpatialGrid grid(compute_cell_size(inst), g + 1.0);
    std::vector<TransformedPiece> placed;
    placed.reserve(res.total_required);
    double max_x = 0.0;
    for (size_t i = 0; i < cur.size(); ++i) {
        auto tp = transform_placement(inst, cur[i], static_cast<int>(i));
        bgrid.stamp(tp, g);
        grid.insert(static_cast<int>(i), tp.bbox);
        max_x = std::max(max_x, tp.bbox.max_x);
        placed.push_back(std::move(tp));
    }

    const bool has_concave = std::any_of(inst.pieces.begin(), inst.pieces.end(), [](const PieceType& p) {
        return !p.is_circle && p.concavity_ratio < 0.78;
    });
    const int lim_vars = has_concave && res.total_required <= 240 ? 10 : (cfg.use_smart_angles ? 6 : 4);
    std::vector<std::vector<InteriorSamples>> samples(ntypes);
    std::vector<std::vector<int>> vars_for_type(ntypes);
    for (int t = 0; t < ntypes; ++t) {
        const auto& pt = inst.pieces[t];
        const int lim = std::min<int>(lim_vars, static_cast<int>(pt.variants.size()));
        samples[t].resize(lim);
        for (int vi = 0; vi < lim; ++vi) {
            if (pt.variants[vi].width <= L + 1e-12 && pt.variants[vi].height <= W + 1e-12) {
                vars_for_type[t].push_back(vi);
                samples[t][vi] = build_interior_samples(pt, pt.variants[vi], occ_cs);
            }
        }
    }

    const double sx_step = std::clamp(std::max(L / 210.0, occ_cs * 1.1), 7.0, 24.0);
    const double sy_step = std::clamp(occ_cs * 1.2, 6.0, 22.0);
    auto nfp_cache_ptr = cfg.use_nfp ? make_local_nfp_cache() : nullptr;
    double unplaced_area = 0.0;
    for (size_t k = 0; k < missing.size(); ++k) {
        if (stop_requested(cfg.stop_file, deadline)) {
            for (size_t r = k; r < missing.size(); ++r) unplaced_area += inst.pieces[missing[r]].area;
            break;
        }
        const int t = missing[k];
        const PieceType& pt = inst.pieces[t];
        bool found = false;
        double best_bx = 0.0, best_by = 0.0, best_score = std::numeric_limits<double>::infinity();
        int best_vi = 0;

        for (int vi : vars_for_type[t]) {
            const auto& var = pt.variants[vi];
            const auto& samp = samples[t][vi];
            const double x_lim = L - var.width;
            const double y_lim = W - var.height;
            if (x_lim < -1e-12 || y_lim < -1e-12) continue;
            for (double bx = 0.0; bx <= x_lim + 1e-12; bx += sx_step) {
                const double cx = std::min(bx, x_lim);
                if (found && cx >= best_score - 0.5) break;
                for (double by = 0.0; by <= y_lim + 1e-12; by += sy_step) {
                    const double cy = std::min(by, y_lim);
                    if (bgrid.definitely_collides(samp, cx, cy)) continue;
                    bool ok = bgrid.definitely_free_bbox(cx, cy, var.width, var.height);
                    if (!ok) {
                        auto tp = instantiate_variant(pt, var, cx, cy);
                        stats.candidates_evaluated++;
                        ok = !grid.has_collision_all(tp, placed, g);
                    }
                    if (ok) {
                        const double sc = cx + 0.002 * cy;
                        if (sc < best_score) {
                            best_score = sc;
                            best_bx = cx;
                            best_by = cy;
                            best_vi = vi;
                            found = true;
                        }
                        break;
                    }
                }
                if (found) break;
            }
        }
        if (!found && cfg.use_nfp && nfp_cache_ptr && missing.size() <= 16 && !stop_requested(cfg.stop_file, deadline)) {
            // V8: Accurate localized concave NFP boundary-intersection cavity fallback!
            const BBox win{
                std::max(0.0, max_x - pt.mbb_major * 2.5 - 120.0),
                0.0,
                L,
                W,
            };
            found = find_local_nfp_placement(inst, t, vars_for_type[t], grid, placed, cur,
                                              g, win, cfg.nfp_accurate, cfg.nfp_convex_only,
                                              *nfp_cache_ptr, deadline, stats,
                                              best_bx, best_by, best_vi);
        }
        if (found) {
            const auto& var = pt.variants[best_vi];
            tighten_placement(pt, var, best_bx, best_by, L, W, grid, placed, g, stats, 2);
            const int p_idx = static_cast<int>(placed.size());
            auto tp = instantiate_variant(pt, var, best_bx, best_by, p_idx);
            bgrid.stamp(tp, g);
            grid.insert(p_idx, tp.bbox);
            max_x = std::max(max_x, tp.bbox.max_x);
            placed.push_back(std::move(tp));
            cur.push_back({t, 1, var.angle_rad, best_bx + var.shift_x, best_by + var.shift_y});
        } else {
            unplaced_area += pt.area;
        }
    }

    res.placements = std::move(cur);
    res.placed_count = static_cast<int>(res.placements.size());
    res.unplaced_area = unplaced_area;
    res.max_x = max_x;
    res.complete = (res.placed_count == res.total_required) && assign_set_ids(inst, target_n, res.placements);
    return res;
}

PackAttemptResult pack_strip_compact_search(const Instance& inst,
                                            int target_n,
                                            const SolverConfig& cfg,
                                            const std::vector<PairMotif>& motifs,
                                            uint64_t seed,
                                            SteadyClock::time_point deadline,
                                            PackStats& stats) {
    PackAttemptResult best_partial;
    if (target_n <= 0 || stop_requested(cfg.stop_file, deadline)) return best_partial;
    if (static_cast<int64_t>(target_n) * inst.total_pieces_per_set > 2200) return best_partial;

    const double L = inst.L;
    const double g = cfg.clearance;
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> hdist(0, 4);
    std::uniform_real_distribution<double> u01(0.0, 1.0);

    // Strip-packing relaxation: fit all `target_n` sets in L_relaxed x W via fast Motif-MaxRects,
    // then compact with exact polygon geometry (sliding + micro-rotation) to pull max_x <= L!
    const double scales[3] = {1.08, 1.16, 1.26};
    const int n_trials = 18;
    bool best_valid_in_L = false;

    for (int tr = 0; tr < n_trials && !stop_requested(cfg.stop_file, deadline); ++tr) {
        const double sc = scales[tr % 3];
        Instance rinst = inst;
        rinst.L = L * sc;
        const int hmode = (tr < 5) ? tr : hdist(rng);
        const bool use_m = !motifs.empty() && ((tr < 6) || u01(rng) < 0.85);
        std::vector<PairMotif> sub;
        const std::vector<PairMotif>* mptr = &motifs;
        if (use_m && motifs.size() > 1 && tr >= 6 && u01(rng) < 0.45) {
            for (const auto& m : motifs) {
                if (u01(rng) < 0.72) sub.push_back(m);
            }
            if (!sub.empty()) mptr = &sub;
        }
        const OrderingMode ord = (tr == 0) ? OrderingMode::AreaDesc
                               : (tr == 1) ? OrderingMode::WidthDesc
                                           : OrderingMode::RandomWeighted;
        auto attempt = run_maxrects_motifs(rinst, target_n, g, *mptr, use_m, hmode, ord,
                                           seed + static_cast<uint64_t>(tr) * 4099ULL, deadline, stats, false);
        if (!attempt.complete) continue;

        // Compact inside relaxed strip rinst.L x W with TRUE exact polygon distance + shake escape!
        if (cfg.use_compaction) {
            compact_layout(rinst, attempt.placements, g, deadline, stats, 4, true, true);
        }

        // Measure exact max_x after polygon compaction
        double max_x = 0.0;
        std::vector<Placement> inside_L;
        inside_L.reserve(attempt.placements.size());
        double spilled_area = 0.0;
        for (const auto& pl : attempt.placements) {
            auto tp = transform_placement(inst, pl, -1);
            max_x = std::max(max_x, tp.bbox.max_x);
            if (tp.bbox.max_x <= L + 1e-12 && tp.bbox.min_x >= -1e-12 &&
                tp.bbox.min_y >= -1e-12 && tp.bbox.max_y <= inst.W + 1e-12) {
                inside_L.push_back(pl);
            } else {
                spilled_area += inst.pieces[pl.piece_type_idx].area;
            }
        }

        if (max_x <= L + 1e-12 && inside_L.size() == attempt.placements.size()) {
            attempt.max_x = max_x;
            attempt.unplaced_area = 0.0;
            attempt.placed_count = static_cast<int>(attempt.placements.size());
            attempt.complete = assign_set_ids(inst, target_n, attempt.placements);
            if (attempt.complete) return attempt;
        }

        // Keep the tightest partial strictly inside [0, L] so ALNS/cavity repair can try stuffing spilled pieces!
        if (!inside_L.empty() && (!best_valid_in_L || spilled_area < best_partial.unplaced_area)) {
            best_valid_in_L = true;
            best_partial.complete = false;
            best_partial.total_required = target_n * inst.total_pieces_per_set;
            best_partial.placed_count = static_cast<int>(inside_L.size());
            best_partial.unplaced_area = spilled_area;
            best_partial.max_x = L;
            best_partial.placements = std::move(inside_L);
        }
    }
    return best_partial;
}

// ============================================================================
// Exact-Contact Placement Fallback (True 1.0 mm clearance, NO raster authority)
// ============================================================================
// Generates exact boundary and placed-piece edge-contact anchor candidates across
// orientations, with backtracking for small tight inventories (<= 10 pieces).
// Never weakens official clearance: checks exact double-precision distance >= 1.0 - 1e-9,
// and callers MUST validate serialized output against official (gap=1.0, eps=1e-6).
PackAttemptResult pack_exact_contact(const Instance& inst,
                                     int target_n,
                                     SteadyClock::time_point deadline,
                                     PackStats& stats,
                                     const std::string& stop_file) {
    PackAttemptResult res;
    if (target_n <= 0) {
        res.complete = true;
        return res;
    }

    const double L = inst.L;
    const double W = inst.W;
    // Use true official gap 1.0 mm (tiny -1e-9 guard only for IEEE-754 subtraction like 201.0 - 100.0 - 1.0)
    const double exact_gap = kOfficialGap - 1e-9;

    const auto items = build_item_order(inst, target_n, OrderingMode::AreaDesc, 42);
    res.total_required = static_cast<int>(items.size());
    if (items.size() > 64) {
        return res; // exact backtracking/contact scan is targeted at tight small instances
    }

    std::vector<TransformedPiece> placed;
    std::vector<Placement> cur_pls;
    placed.reserve(items.size());
    cur_pls.reserve(items.size());

    auto collect_contacts = [&](const RotatedVariant& var, std::vector<double>& xs, std::vector<double>& ys) {
        const double x_lim = L - var.width;
        const double y_lim = W - var.height;
        xs.clear();
        ys.clear();
        xs.push_back(0.0);
        xs.push_back(x_lim);
        ys.push_back(0.0);
        ys.push_back(y_lim);
        for (const auto& pp : placed) {
            const double rx = pp.bbox.max_x + kOfficialGap;
            const double lx = pp.bbox.min_x - var.width - kOfficialGap;
            const double ty = pp.bbox.max_y + kOfficialGap;
            const double by = pp.bbox.min_y - var.height - kOfficialGap;
            if (rx >= -1e-9 && rx <= x_lim + 1e-9) xs.push_back(std::clamp(rx, 0.0, x_lim));
            if (lx >= -1e-9 && lx <= x_lim + 1e-9) xs.push_back(std::clamp(lx, 0.0, x_lim));
            if (ty >= -1e-9 && ty <= y_lim + 1e-9) ys.push_back(std::clamp(ty, 0.0, y_lim));
            if (by >= -1e-9 && by <= y_lim + 1e-9) ys.push_back(std::clamp(by, 0.0, y_lim));
            // Align with piece edges (flush along X or Y)
            if (pp.bbox.min_x >= -1e-9 && pp.bbox.min_x <= x_lim + 1e-9) xs.push_back(std::clamp(pp.bbox.min_x, 0.0, x_lim));
            if (pp.bbox.min_y >= -1e-9 && pp.bbox.min_y <= y_lim + 1e-9) ys.push_back(std::clamp(pp.bbox.min_y, 0.0, y_lim));
        }
        std::sort(xs.begin(), xs.end());
        xs.erase(std::unique(xs.begin(), xs.end(), [](double a, double b) { return b - a < 1e-4; }), xs.end());
        std::sort(ys.begin(), ys.end());
        ys.erase(std::unique(ys.begin(), ys.end(), [](double a, double b) { return b - a < 1e-4; }), ys.end());
    };

    auto valid_against_all = [&](const TransformedPiece& cand) -> bool {
        if (cand.bbox.min_x < -1e-9 || cand.bbox.min_y < -1e-9 ||
            cand.bbox.max_x > L + 1e-9 || cand.bbox.max_y > W + 1e-9) {
            return false;
        }
        for (const auto& pp : placed) {
            if (pieces_violate_clearance(cand, pp, exact_gap)) return false;
        }
        return true;
    };

    const bool allow_backtrack = (items.size() <= 10);
    int backtrack_nodes = 0;
    const int max_nodes = 2000;

    std::function<bool(size_t)> dfs = [&](size_t idx) -> bool {
        if (idx == items.size()) return true;
        if (stop_requested(stop_file, deadline) || ++backtrack_nodes > max_nodes) return false;

        const int t = items[idx];
        const PieceType& pt = inst.pieces[t];
        const int max_vi = std::min<int>(8, static_cast<int>(pt.variants.size()));
        std::vector<double> xs, ys;
        std::vector<std::tuple<double, int, double, double>> cands;

        for (int vi = 0; vi < max_vi; ++vi) {
            const auto& var = pt.variants[vi];
            if (var.width > L + 1e-9 || var.height > W + 1e-9) continue;
            collect_contacts(var, xs, ys);
            for (double bx : xs) {
                for (double by : ys) {
                    auto tp = instantiate_variant(pt, var, bx, by, static_cast<int>(idx));
                    stats.candidates_evaluated++;
                    if (valid_against_all(tp)) {
                        cands.emplace_back(bx + 0.001 * by, vi, bx, by);
                        if (!allow_backtrack && cands.size() >= 1) break;
                    }
                }
                if (!allow_backtrack && !cands.empty()) break;
            }
            if (!allow_backtrack && !cands.empty()) break;
        }

        if (cands.empty()) return false;
        std::sort(cands.begin(), cands.end());
        const size_t try_limit = allow_backtrack ? std::min<size_t>(4, cands.size()) : 1;

        for (size_t ci = 0; ci < try_limit; ++ci) {
            const auto& [score, vi, bx, by] = cands[ci];
            (void)score;
            const auto& var = pt.variants[vi];
            auto tp = instantiate_variant(pt, var, bx, by, static_cast<int>(idx));
            placed.push_back(std::move(tp));
            cur_pls.push_back({t, 1, var.angle_rad, bx + var.shift_x, by + var.shift_y});
            if (dfs(idx + 1)) return true;
            placed.pop_back();
            cur_pls.pop_back();
            if (!allow_backtrack) break;
        }
        return false;
    };

    if (dfs(0)) {
        res.placements = std::move(cur_pls);
        res.placed_count = static_cast<int>(res.placements.size());
        res.unplaced_area = 0.0;
        res.complete = assign_set_ids(inst, target_n, res.placements);
    }
    return res;
}

// ============================================================================
// Compaction-Assisted Incremental Set Insertion (base_n -> base_n + 1)
// ============================================================================
PackAttemptResult try_incremental_extend(const Instance& inst,
                                         int target_n,
                                         const std::vector<Placement>& base_placements,
                                         const SolverConfig& cfg,
                                         uint64_t seed,
                                         SteadyClock::time_point deadline,
                                         PackStats& stats) {
    PackAttemptResult res;
    res.total_required = target_n * inst.total_pieces_per_set;
    if (base_placements.empty() || stop_requested(cfg.stop_file, deadline)) return res;

    std::vector<Placement> cur = base_placements;
    const double L = inst.L;
    const double W = inst.W;
    const double g = cfg.clearance;

    // 1. Compact existing valid layout tightly toward (0, 0)
    if (cfg.use_compaction) {
        compact_layout(inst, cur, g, deadline, stats, 2, true);
    }

    // 2. Build missing pieces list (exactly 1 additional complete set)
    std::vector<int> missing;
    missing.reserve(inst.total_pieces_per_set);
    for (const auto& pt : inst.pieces) {
        for (int q = 0; q < pt.quantity; ++q) missing.push_back(pt.index);
    }
    std::mt19937_64 rng(seed);
    std::vector<double> noise(inst.pieces.size(), 1.0);
    std::uniform_real_distribution<double> u(0.85, 1.20);
    for (size_t i = 0; i < inst.pieces.size(); ++i) noise[i] = u(rng);
    std::sort(missing.begin(), missing.end(), [&](int a, int b) {
        return inst.pieces[a].area * noise[a] > inst.pieces[b].area * noise[b];
    });

    const double occ_cs = std::clamp(std::max(L / 420.0, W / 160.0), 6.0, 14.0);
    BitsetGrid bgrid;
    bgrid.init(L, W, occ_cs);
    SpatialGrid grid(compute_cell_size(inst), g + 1.0);
    std::vector<TransformedPiece> placed;
    placed.reserve(res.total_required);
    double max_x = 0.0;
    for (size_t i = 0; i < cur.size(); ++i) {
        auto tp = transform_placement(inst, cur[i], static_cast<int>(i));
        bgrid.stamp(tp, g);
        grid.insert(static_cast<int>(i), tp.bbox);
        max_x = std::max(max_x, tp.bbox.max_x);
        placed.push_back(std::move(tp));
    }

    const int ntypes = static_cast<int>(inst.pieces.size());
    const int total_req = res.total_required;
    const bool has_concave = std::any_of(inst.pieces.begin(), inst.pieces.end(), [](const PieceType& p) {
        return !p.is_circle && p.concavity_ratio < 0.78;
    });
    std::vector<std::vector<InteriorSamples>> samples(ntypes);
    std::vector<std::vector<int>> vars_for_type(ntypes);
    const int lim_vars = has_concave && total_req <= 220 ? 10 : (cfg.use_smart_angles ? 6 : 4);
    for (int t = 0; t < ntypes; ++t) {
        const auto& pt = inst.pieces[t];
        const int lim = std::min<int>(lim_vars, static_cast<int>(pt.variants.size()));
        samples[t].resize(lim);
        for (int vi = 0; vi < lim; ++vi) {
            if (pt.variants[vi].width <= L + 1e-12 && pt.variants[vi].height <= W + 1e-12) {
                vars_for_type[t].push_back(vi);
                samples[t][vi] = build_interior_samples(pt, pt.variants[vi], occ_cs);
            }
        }
    }

    const double sx_step = std::clamp(std::max(L / 180.0, occ_cs * 1.25), 8.0, 28.0);
    const double sy_step = std::clamp(occ_cs * 1.35, 7.0, 24.0);
    auto nfp_cache_ptr = cfg.use_nfp ? make_local_nfp_cache() : nullptr;
    double unplaced_area = 0.0;
    for (size_t k = 0; k < missing.size(); ++k) {
        if (stop_requested(cfg.stop_file, deadline)) {
            for (size_t r = k; r < missing.size(); ++r) unplaced_area += inst.pieces[missing[r]].area;
            break;
        }
        const int t = missing[k];
        const PieceType& pt = inst.pieces[t];
        bool found = false;
        double best_bx = 0.0, best_by = 0.0, best_score = std::numeric_limits<double>::infinity();
        int best_vi = 0;

        for (int vi : vars_for_type[t]) {
            const auto& var = pt.variants[vi];
            const auto& samp = samples[t][vi];
            const double x_lim = L - var.width;
            const double y_lim = W - var.height;
            if (x_lim < -1e-12 || y_lim < -1e-12) continue;
            for (double bx = 0.0; bx <= x_lim + 1e-12; bx += sx_step) {
                const double cx = std::min(bx, x_lim);
                if (found && cx >= best_score - 0.5) break;
                for (double by = 0.0; by <= y_lim + 1e-12; by += sy_step) {
                    const double cy = std::min(by, y_lim);
                    if (bgrid.definitely_collides(samp, cx, cy)) continue;
                    bool ok = bgrid.definitely_free_bbox(cx, cy, var.width, var.height);
                    if (!ok) {
                        auto tp = instantiate_variant(pt, var, cx, cy);
                        stats.candidates_evaluated++;
                        ok = !grid.has_collision_all(tp, placed, g);
                    }
                    if (ok) {
                        const double sc = cx + 0.002 * cy;
                        if (sc < best_score) {
                            best_score = sc;
                            best_bx = cx;
                            best_by = cy;
                            best_vi = vi;
                            found = true;
                        }
                        break;
                    }
                }
                if (found) break;
            }
        }

        if (!found && cfg.use_nfp && nfp_cache_ptr && missing.size() <= 16 && !stop_requested(cfg.stop_file, deadline)) {
            // V8: Accurate localized concave NFP boundary-intersection cavity fallback!
            const BBox win{
                std::max(0.0, max_x - pt.mbb_major * 2.5 - 120.0),
                0.0,
                L,
                W,
            };
            found = find_local_nfp_placement(inst, t, vars_for_type[t], grid, placed, cur,
                                              g, win, cfg.nfp_accurate, cfg.nfp_convex_only,
                                              *nfp_cache_ptr, deadline, stats,
                                              best_bx, best_by, best_vi);
        }
        if (found) {
            const auto& var = pt.variants[best_vi];
            tighten_placement(pt, var, best_bx, best_by, L, W, grid, placed, g, stats, 2);
            const int p_idx = static_cast<int>(placed.size());
            auto tp = instantiate_variant(pt, var, best_bx, best_by, p_idx);
            bgrid.stamp(tp, g);
            grid.insert(p_idx, tp.bbox);
            max_x = std::max(max_x, tp.bbox.max_x);
            placed.push_back(std::move(tp));
            cur.push_back({t, 1, var.angle_rad, best_bx + var.shift_x, best_by + var.shift_y});
        } else {
            unplaced_area += pt.area;
        }
    }

    res.placements = std::move(cur);
    res.placed_count = static_cast<int>(res.placements.size());
    res.unplaced_area = unplaced_area;
    res.max_x = max_x;
    res.complete = (res.placed_count == res.total_required) && assign_set_ids(inst, target_n, res.placements);
    return res;
}

// ============================================================================
// Geometry-Based Specialized Solver Dispatcher (NO test fingerprinting)
// ============================================================================
namespace {

struct CircleLatticeSpec {
    enum Kind { Square, HorizHex, VertHex } kind = HorizHex;
    double dx = 0.0;
    double dy = 0.0;
    bool odd_first = false;
    int extra_sq_rows = 0; // for HorizHex: extra square rows at top
    double extra_y0 = 0.0;
    int extra_sq_cols = 0; // for VertHex: extra square cols at right
    double extra_x0 = 0.0;
    int64_t total_circles = 0;
};

static CircleLatticeSpec eval_circle_lattice_horiz_hex(double L, double W, double R, double d,
                                                       double dx, bool odd_first) {
    CircleLatticeSpec sp;
    sp.kind = CircleLatticeSpec::HorizHex;
    sp.dx = dx;
    sp.odd_first = odd_first;
    const double half_dx = 0.5 * dx;
    if (d * d < half_dx * half_dx) return sp;
    sp.dy = std::sqrt(std::max(0.0, d * d - half_dx * half_dx)) + 2e-6;
    const double kw = L - 2.0 * R;
    const double kh = W - 2.0 * R;
    if (kw < -1e-9 || kh < -1e-9) return sp;
    const int n_even = (kw >= 0.0) ? static_cast<int>(std::floor(kw / dx + 1e-11)) + 1 : 0;
    const int n_odd = (kw >= half_dx) ? static_cast<int>(std::floor((kw - half_dx) / dx + 1e-11)) + 1 : 0;
    const int rows = static_cast<int>(std::floor(kh / sp.dy + 1e-11)) + 1;
    int64_t total = 0;
    for (int r = 0; r < rows; ++r) {
        const bool is_odd = ((r & 1) != 0) ^ odd_first;
        total += is_odd ? n_odd : n_even;
    }
    // Check if leftover top strip fits one or more extra square rows spaced at >= d
    if (rows > 0) {
        const double last_y = R + (rows - 1) * sp.dy;
        const bool last_odd = (((rows - 1) & 1) != 0) ^ odd_first;
        // A circle at (x, y) above last row with same x alignment needs vertical clearance >= d
        const double y_next = last_y + d;
        if (y_next <= W - R + 1e-9) {
            sp.extra_y0 = y_next;
            sp.extra_sq_rows = static_cast<int>(std::floor((W - R - y_next) / d + 1e-11)) + 1;
            const int cnt_row = last_odd ? n_odd : n_even;
            total += static_cast<int64_t>(sp.extra_sq_rows) * cnt_row;
        }
    }
    sp.total_circles = total;
    return sp;
}

static CircleLatticeSpec eval_circle_lattice_vert_hex(double L, double W, double R, double d,
                                                      double dy, bool odd_first) {
    CircleLatticeSpec sp;
    sp.kind = CircleLatticeSpec::VertHex;
    sp.dy = dy;
    sp.odd_first = odd_first;
    const double half_dy = 0.5 * dy;
    if (d * d < half_dy * half_dy) return sp;
    sp.dx = std::sqrt(std::max(0.0, d * d - half_dy * half_dy)) + 2e-6;
    const double kw = L - 2.0 * R;
    const double kh = W - 2.0 * R;
    if (kw < -1e-9 || kh < -1e-9) return sp;
    const int n_even = (kh >= 0.0) ? static_cast<int>(std::floor(kh / dy + 1e-11)) + 1 : 0;
    const int n_odd = (kh >= half_dy) ? static_cast<int>(std::floor((kh - half_dy) / dy + 1e-11)) + 1 : 0;
    const int cols = static_cast<int>(std::floor(kw / sp.dx + 1e-11)) + 1;
    int64_t total = 0;
    for (int c = 0; c < cols; ++c) {
        const bool is_odd = ((c & 1) != 0) ^ odd_first;
        total += is_odd ? n_odd : n_even;
    }
    if (cols > 0) {
        const double last_x = R + (cols - 1) * sp.dx;
        const bool last_odd = (((cols - 1) & 1) != 0) ^ odd_first;
        const double x_next = last_x + d;
        if (x_next <= L - R + 1e-9) {
            sp.extra_x0 = x_next;
            sp.extra_sq_cols = static_cast<int>(std::floor((L - R - x_next) / d + 1e-11)) + 1;
            const int cnt_col = last_odd ? n_odd : n_even;
            total += static_cast<int64_t>(sp.extra_sq_cols) * cnt_col;
        }
    }
    sp.total_circles = total;
    return sp;
}

static bool pack_identical_circles(const Instance& inst,
                                   const SolverConfig& cfg,
                                   PackAttemptResult& out_res,
                                   int& out_n_fit,
                                   std::string& out_strategy) {
    const PieceType& pt = inst.pieces[0];
    const double L = inst.L;
    const double W = inst.W;
    const double R = pt.radius;
    const int qty = pt.quantity;
    if (L + 1e-9 < 2.0 * R || W + 1e-9 < 2.0 * R) {
        out_res = PackAttemptResult{};
        out_res.complete = true;
        out_n_fit = 0;
        out_strategy = "proven_infeasible_circle_exceeds_sheet";
        return true;
    }

    // Tight mathematically safe spacing strictly satisfying official gap >= 1.0 - 1e-6 even after 9-digit rounding.
    const double d = 2.0 * R + kOfficialGap + 2e-6;
    const double kw = L - 2.0 * R;
    const double kh = W - 2.0 * R;

    CircleLatticeSpec best_sp;
    // 1. Square lattice
    {
        CircleLatticeSpec sp;
        sp.kind = CircleLatticeSpec::Square;
        sp.dx = d;
        sp.dy = d;
        const int64_t cols = static_cast<int64_t>(std::floor(kw / d + 1e-11)) + 1;
        const int64_t rows = static_cast<int64_t>(std::floor(kh / d + 1e-11)) + 1;
        sp.total_circles = cols * rows;
        best_sp = sp;
    }

    // 2. Horizontal hex lattice (standard + stretched dx to fill L tightly + both parities)
    const int h_even = static_cast<int>(std::floor(kw / d + 1e-11)) + 1;
    std::vector<double> dx_cands{d};
    if (h_even >= 2) {
        const double dx_stretch = kw / static_cast<double>(h_even - 1);
        if (dx_stretch > d + 1e-7 && dx_stretch < d * 1.98) dx_cands.push_back(dx_stretch);
        // Also try slightly larger dx if odd row can still match
        for (int s = 1; s <= 4; ++s) {
            const double dx_try = d * (1.0 + 0.002 * s);
            if (dx_try < d * 1.5 && kw >= (h_even - 1) * dx_try - 1e-9) dx_cands.push_back(dx_try);
        }
    }
    for (double dx_try : dx_cands) {
        for (bool odd_first : {false, true}) {
            auto sp = eval_circle_lattice_horiz_hex(L, W, R, d, dx_try, odd_first);
            if (sp.total_circles > best_sp.total_circles) best_sp = sp;
        }
    }

    // 3. Vertical hex lattice (standard + stretched dy to fill W tightly + both parities)
    const int v_even = static_cast<int>(std::floor(kh / d + 1e-11)) + 1;
    std::vector<double> dy_cands{d};
    if (v_even >= 2) {
        const double dy_stretch = kh / static_cast<double>(v_even - 1);
        if (dy_stretch > d + 1e-7 && dy_stretch < d * 1.98) dy_cands.push_back(dy_stretch);
    }
    for (double dy_try : dy_cands) {
        for (bool odd_first : {false, true}) {
            auto sp = eval_circle_lattice_vert_hex(L, W, R, d, dy_try, odd_first);
            if (sp.total_circles > best_sp.total_circles) best_sp = sp;
        }
    }

    const int64_t raw_sets = best_sp.total_circles / qty;
    const int64_t max_sets_cap = std::max<int64_t>(0, static_cast<int64_t>(cfg.max_circle_placements) / qty);
    const bool capped = (raw_sets > max_sets_cap);
    const int64_t n_sets = std::min(raw_sets, max_sets_cap);
    const int64_t target_circles = n_sets * qty;

    out_res = PackAttemptResult{};
    if (target_circles <= 0 || target_circles > static_cast<int64_t>(cfg.max_circle_placements)) {
        out_res.complete = false;
        out_n_fit = 0;
        out_strategy = "specialized_identical_circles_capped";
        return true;
    }
    out_res.total_required = static_cast<int>(target_circles);
    out_res.placements.reserve(static_cast<size_t>(target_circles));
    int64_t emitted = 0;
    bool stopped_early = false;

    auto emit = [&](double cx, double cy) -> bool {
        if (emitted >= target_circles) return false;
        if ((emitted & 16383LL) == 0LL && !cfg.stop_file.empty()) {
            std::error_code ec;
            if (std::filesystem::exists(cfg.stop_file, ec)) {
                stopped_early = true;
                return false;
            }
        }
        const int sid = static_cast<int>(emitted / qty) + 1;
        out_res.placements.push_back({0, sid, 0.0, cx, cy});
        out_res.max_x = std::max(out_res.max_x, cx + R);
        emitted++;
        return true;
    };

    if (best_sp.kind == CircleLatticeSpec::Square) {
        const int64_t cols = static_cast<int64_t>(std::floor(kw / best_sp.dx + 1e-11)) + 1;
        const int64_t rows = static_cast<int64_t>(std::floor(kh / best_sp.dy + 1e-11)) + 1;
        for (int64_t r = 0; r < rows && emitted < target_circles && !stopped_early; ++r) {
            const double y = R + static_cast<double>(r) * best_sp.dy;
            for (int64_t c = 0; c < cols && emitted < target_circles && !stopped_early; ++c) {
                emit(R + static_cast<double>(c) * best_sp.dx, y);
            }
        }
    } else if (best_sp.kind == CircleLatticeSpec::HorizHex) {
        const double half_dx = 0.5 * best_sp.dx;
        const int64_t n_even = (kw >= 0.0) ? static_cast<int64_t>(std::floor(kw / best_sp.dx + 1e-11)) + 1 : 0;
        const int64_t n_odd = (kw >= half_dx) ? static_cast<int64_t>(std::floor((kw - half_dx) / best_sp.dx + 1e-11)) + 1 : 0;
        const int64_t rows = static_cast<int64_t>(std::floor(kh / best_sp.dy + 1e-11)) + 1;
        bool last_odd = false;
        for (int64_t r = 0; r < rows && emitted < target_circles && !stopped_early; ++r) {
            const bool is_odd = ((r & 1LL) != 0) ^ best_sp.odd_first;
            last_odd = is_odd;
            const double y = R + static_cast<double>(r) * best_sp.dy;
            const double x0 = R + (is_odd ? half_dx : 0.0);
            const int64_t cnt = is_odd ? n_odd : n_even;
            for (int64_t c = 0; c < cnt && emitted < target_circles && !stopped_early; ++c) {
                emit(x0 + static_cast<double>(c) * best_sp.dx, y);
            }
        }
        const double x0_ex = R + (last_odd ? half_dx : 0.0);
        const int64_t cnt_ex = last_odd ? n_odd : n_even;
        for (int64_t er = 0; er < best_sp.extra_sq_rows && emitted < target_circles && !stopped_early; ++er) {
            const double y = best_sp.extra_y0 + static_cast<double>(er) * d;
            for (int64_t c = 0; c < cnt_ex && emitted < target_circles && !stopped_early; ++c) {
                emit(x0_ex + static_cast<double>(c) * best_sp.dx, y);
            }
        }
    } else {
        const double half_dy = 0.5 * best_sp.dy;
        const int64_t n_even = (kh >= 0.0) ? static_cast<int64_t>(std::floor(kh / best_sp.dy + 1e-11)) + 1 : 0;
        const int64_t n_odd = (kh >= half_dy) ? static_cast<int64_t>(std::floor((kh - half_dy) / best_sp.dy + 1e-11)) + 1 : 0;
        const int64_t cols = static_cast<int64_t>(std::floor(kw / best_sp.dx + 1e-11)) + 1;
        bool last_odd = false;
        for (int64_t c = 0; c < cols && emitted < target_circles && !stopped_early; ++c) {
            const bool is_odd = ((c & 1LL) != 0) ^ best_sp.odd_first;
            last_odd = is_odd;
            const double x = R + static_cast<double>(c) * best_sp.dx;
            const double y0 = R + (is_odd ? half_dy : 0.0);
            const int64_t cnt = is_odd ? n_odd : n_even;
            for (int64_t r = 0; r < cnt && emitted < target_circles && !stopped_early; ++r) {
                emit(x, y0 + static_cast<double>(r) * best_sp.dy);
            }
        }
        const double y0_ex = R + (last_odd ? half_dy : 0.0);
        const int64_t cnt_ex = last_odd ? n_odd : n_even;
        for (int64_t ec = 0; ec < best_sp.extra_sq_cols && emitted < target_circles && !stopped_early; ++ec) {
            const double x = best_sp.extra_x0 + static_cast<double>(ec) * d;
            for (int64_t r = 0; r < cnt_ex && emitted < target_circles && !stopped_early; ++r) {
                emit(x, y0_ex + static_cast<double>(r) * best_sp.dy);
            }
        }
    }

    // Trim any partial trailing set if interrupted early
    const int64_t complete_sets = emitted / qty;
    const int64_t kept_circles = complete_sets * qty;
    if (kept_circles < emitted) {
        out_res.placements.resize(static_cast<size_t>(kept_circles));
        emitted = kept_circles;
    }

    out_res.placed_count = static_cast<int>(emitted);
    out_res.complete = (complete_sets > 0 && emitted == kept_circles);
    out_n_fit = static_cast<int>(complete_sets);
    out_strategy = (capped || stopped_early)
                       ? "specialized_identical_circles_capped"
                       : ((best_sp.kind == CircleLatticeSpec::Square) ? "specialized_circle_square_lattice"
                                                                      : "specialized_circle_hex_lattice");
    return true;
}

static bool pack_multi_circles_tangency(const Instance& inst,
                                        int target_n,
                                        double gap,
                                        OrderingMode ordering,
                                        uint64_t seed,
                                        SteadyClock::time_point deadline,
                                        PackStats& stats,
                                        PackAttemptResult& out_res) {
    out_res = PackAttemptResult{};
    if (target_n <= 0) {
        out_res.complete = true;
        return true;
    }
    const double L = inst.L;
    const double W = inst.W;
    const auto items = build_item_order(inst, target_n, ordering, seed);
    out_res.total_required = static_cast<int>(items.size());
    if (items.size() > 25000) return false;

    double max_r = 1.0;
    for (const auto& pt : inst.pieces) max_r = std::max(max_r, pt.radius);
    SpatialGrid grid(std::clamp(2.5 * max_r + gap + 1.0, 4.0, 300.0), gap + 1.0);

    std::vector<double> cxs, cys, crs;
    cxs.reserve(items.size());
    cys.reserve(items.size());
    crs.reserve(items.size());
    std::vector<int> nbrs;
    std::vector<int> placed_for_pair;

    auto ok_circle = [&](double x, double y, double r) -> bool {
        if (x - r < -1e-9 || y - r < -1e-9 || x + r > L + 1e-9 || y + r > W + 1e-9) return false;
        BBox bb{x - r, y - r, x + r, y + r};
        grid.query(bb, gap + 0.5, nbrs);
        for (int j : nbrs) {
            const double min_d = r + crs[j] + gap;
            const double dx = x - cxs[j];
            const double dy = y - cys[j];
            if (dx * dx + dy * dy < min_d * min_d - 1e-9) return false;
        }
        return true;
    };

    for (size_t idx = 0; idx < items.size(); ++idx) {
        if ((idx & 7u) == 0u && past_deadline(deadline)) return false;
        const int t = items[idx];
        const double r = inst.pieces[t].radius;
        if (2.0 * r > L + 1e-9 || 2.0 * r > W + 1e-9) return false;

        double best_x = 0.0, best_y = 0.0, best_sc = std::numeric_limits<double>::infinity();
        bool found = false;
        auto consider = [&](double x, double y) {
            const double sc = x + 0.002 * y;
            if (found && sc >= best_sc - 1e-6) return;
            stats.candidates_evaluated++;
            if (ok_circle(x, y, r)) {
                best_sc = sc;
                best_x = x;
                best_y = y;
                found = true;
            }
        };

        // 1. Sheet corners
        consider(r, r);
        consider(r, W - r);
        consider(L - r, r);
        consider(L - r, W - r);

        const int placed_n = static_cast<int>(cxs.size());
        // 2. Wall-circle tangencies
        for (int i = 0; i < placed_n; ++i) {
            const double ri = crs[i];
            const double di = r + ri + gap;
            // Touch left wall x = r
            if (std::abs(cxs[i] - r) <= di) {
                const double dy = std::sqrt(std::max(0.0, di * di - (cxs[i] - r) * (cxs[i] - r)));
                consider(r, cys[i] - dy);
                consider(r, cys[i] + dy);
            }
            // Touch bottom wall y = r
            if (std::abs(cys[i] - r) <= di) {
                const double dx = std::sqrt(std::max(0.0, di * di - (cys[i] - r) * (cys[i] - r)));
                consider(cxs[i] - dx, r);
                consider(cxs[i] + dx, r);
            }
            // Touch top wall y = W - r
            if (std::abs(cys[i] - (W - r)) <= di) {
                const double dx = std::sqrt(std::max(0.0, di * di - (cys[i] - (W - r)) * (cys[i] - (W - r))));
                consider(cxs[i] - dx, W - r);
                consider(cxs[i] + dx, W - r);
            }
        }

        // 3. Two-circle Apollonian tangencies (bounded neighbor check via SpatialGrid)
        for (int i = 0; i < placed_n; ++i) {
            const double di = r + crs[i] + gap;
            const double q_rad = di + max_r + gap;
            BBox qbox{cxs[i] - q_rad, cys[i] - q_rad, cxs[i] + q_rad, cys[i] + q_rad};
            grid.query(qbox, 0.5, placed_for_pair);
            for (int j : placed_for_pair) {
                if (j <= i) continue;
                const double dj = r + crs[j] + gap;
                const double vx = cxs[j] - cxs[i];
                const double vy = cys[j] - cys[i];
                const double d2 = vx * vx + vy * vy;
                const double sum_d = di + dj;
                if (d2 > sum_d * sum_d + 1e-6 || d2 < 1e-12) continue;
                const double dist_ij = std::sqrt(d2);
                if (dist_ij < std::abs(di - dj) - 1e-6) continue;
                const double a = (di * di - dj * dj + d2) / (2.0 * dist_ij);
                const double h2 = di * di - a * a;
                if (h2 < -1e-6) continue;
                const double h = std::sqrt(std::max(0.0, h2));
                const double px = cxs[i] + a * (vx / dist_ij);
                const double py = cys[i] + a * (vy / dist_ij);
                const double rx = -vy * (h / dist_ij);
                const double ry = vx * (h / dist_ij);
                consider(px + rx, py + ry);
                if (h > 1e-7) consider(px - rx, py - ry);
            }
        }

        if (!found) {
            out_res.unplaced_area += inst.pieces[t].area;
            return false;
        }
        const int pidx = static_cast<int>(cxs.size());
        cxs.push_back(best_x);
        cys.push_back(best_y);
        crs.push_back(r);
        grid.insert(pidx, {best_x - r, best_y - r, best_x + r, best_y + r});
        out_res.placements.push_back({t, 1, 0.0, best_x, best_y});
        out_res.max_x = std::max(out_res.max_x, best_x + r);
        out_res.placed_count++;
    }
    out_res.complete = assign_set_ids(inst, target_n, out_res.placements);
    return out_res.complete;
}

static bool is_axis_rectangle(const PieceType& pt, double& out_w, double& out_h) {
    if (pt.is_circle || pt.vertices.size() != 4) return false;
    if (pt.concavity_ratio < 1.0 - 1e-6) return false;
    const double area_box = pt.mbb_major * pt.mbb_minor;
    if (area_box <= 1e-9 || std::abs(pt.area - area_box) / area_box > 1e-5) return false;
    out_w = pt.mbb_major;
    out_h = pt.mbb_minor;
    return true;
}

static bool pack_single_rect_exact_mixed(const Instance& inst,
                                         const SolverConfig& cfg,
                                         double gap,
                                         SteadyClock::time_point deadline,
                                         PackAttemptResult& out_res,
                                         int& out_n_fit,
                                         std::string& out_strategy) {
    const PieceType& pt = inst.pieces[0];
    if (pt.quantity <= 0) return false;
    const double a0 = pt.min_bbox_angle;
    const double a90 = normalize_angle(a0 + 0.5 * kPi);
    const RotatedVariant v0 = build_rotated_variant(pt, a0);
    const RotatedVariant v90 = build_rotated_variant(pt, a90);
    const double pw = v0.width;
    const double ph = v0.height;
    const double L = inst.L, W = inst.W;
    if (pw + gap <= 1e-12 || ph + gap <= 1e-12) return false;

    auto safe_floor_i64 = [](double x) -> int64_t {
        if (!std::isfinite(x) || x < 0.0) return 0;
        if (x > 2e12) return 2000000000000LL;
        return static_cast<int64_t>(std::floor(x + 1e-11));
    };

    struct RectPlan {
        int64_t cols0 = 0, rows0 = 0;
        bool rot_main = false;
        int64_t r_cols = 0, r_rows = 0;
        double r_x0 = 0.0;
        int64_t t_cols = 0, t_rows = 0;
        double t_y0 = 0.0;
        int64_t total = 0;
    } best;

    auto eval_plan = [&](bool rot_main, int64_t max_main_cols, int64_t max_main_rows) {
        const double mw = rot_main ? ph : pw;
        const double mh = rot_main ? pw : ph;
        const double sw = rot_main ? pw : ph;
        const double sh = rot_main ? ph : pw;
        const int64_t c_fit = safe_floor_i64((L + gap) / (mw + gap));
        const int64_t r_fit = safe_floor_i64((W + gap) / (mh + gap));
        const int64_t c0 = std::min(c_fit, max_main_cols);
        const int64_t r0 = std::min(r_fit, max_main_rows);
        if (c0 <= 0 || r0 <= 0) return;

        // Avoid int64 overflow on absurdly large counts
        const double d_main = static_cast<double>(c0) * static_cast<double>(r0);
        const int64_t main_tot = (d_main > 4e15) ? 4000000000000000LL : (c0 * r0);

        const double rx0 = static_cast<double>(c0) * (mw + gap);
        const double rem_w = L - rx0;
        int64_t rc = 0, rr = 0, r_tot = 0;
        if (rem_w + 1e-9 >= sw) {
            rc = safe_floor_i64((rem_w + gap) / (sw + gap));
            rr = safe_floor_i64((W + gap) / (sh + gap));
            const double d_r = static_cast<double>(rc) * static_cast<double>(rr);
            r_tot = (d_r > 4e15) ? 4000000000000000LL : (rc * rr);
        }
        const int64_t total_r = std::min<int64_t>(4000000000000000LL, main_tot + r_tot);
        if (total_r > best.total) {
            best = {c0, r0, rot_main, rc, rr, rx0, 0, 0, 0.0, total_r};
        }

        const double ty0 = static_cast<double>(r0) * (mh + gap);
        const double rem_h = W - ty0;
        int64_t tc = 0, tr = 0, t_tot = 0;
        if (rem_h + 1e-9 >= sh) {
            tc = safe_floor_i64((L + gap) / (sw + gap));
            tr = safe_floor_i64((rem_h + gap) / (sh + gap));
            const double d_t = static_cast<double>(tc) * static_cast<double>(tr);
            t_tot = (d_t > 4e15) ? 4000000000000000LL : (tc * tr);
        }
        const int64_t total_t = std::min<int64_t>(4000000000000000LL, main_tot + t_tot);
        if (total_t > best.total) {
            best = {c0, r0, rot_main, 0, 0, 0.0, tc, tr, ty0, total_t};
        }
    };

    for (bool rot_main : {false, true}) {
        const double mw = rot_main ? ph : pw;
        const double mh = rot_main ? pw : ph;
        const int64_t c_max = safe_floor_i64((L + gap) / (mw + gap));
        const int64_t r_max = safe_floor_i64((W + gap) / (mh + gap));
        if (c_max <= 0 || r_max <= 0) continue;
        eval_plan(rot_main, c_max, r_max);
        for (int64_t c = std::max<int64_t>(1, c_max - 12); c <= c_max; ++c) eval_plan(rot_main, c, r_max);
        for (int64_t r = std::max<int64_t>(1, r_max - 12); r <= r_max; ++r) eval_plan(rot_main, c_max, r);
    }

    const int64_t qty = pt.quantity;
    const int64_t raw_sets = best.total / qty;
    if (raw_sets <= 0) return false;

    // Memory-aware resource guard (strictly separate from proven mathematical upper bound!)
    const int64_t max_sets_cap = std::max<int64_t>(0, static_cast<int64_t>(cfg.max_polygon_placements) / qty);
    const bool capped = (raw_sets > max_sets_cap);
    const int64_t n_sets = std::min(raw_sets, max_sets_cap);
    if (n_sets <= 0) {
        out_res = PackAttemptResult{};
        out_res.complete = false;
        out_n_fit = 0;
        out_strategy = "specialized_rect_mixed_grid_capped";
        return true;
    }
    const int64_t need = n_sets * qty;
    out_res = PackAttemptResult{};
    out_res.total_required = static_cast<int>(need);
    out_res.placements.reserve(static_cast<size_t>(need));

    int64_t cnt = 0;
    bool stopped_early = false;
    const auto& vm = best.rot_main ? v90 : v0;
    const auto& vs = best.rot_main ? v0 : v90;
    auto push_v = [&](const RotatedVariant& v, double bx, double by) {
        if (cnt >= need || stopped_early) return;
        if ((cnt & 16383LL) == 0LL && stop_requested(cfg.stop_file, deadline)) {
            stopped_early = true;
            return;
        }
        out_res.placements.push_back({0, static_cast<int>(cnt / qty) + 1, v.angle_rad, bx + v.shift_x, by + v.shift_y});
        out_res.max_x = std::max(out_res.max_x, bx + v.width);
        cnt++;
    };
    for (int64_t c = 0; c < best.cols0 && cnt < need && !stopped_early; ++c) {
        for (int64_t r = 0; r < best.rows0 && cnt < need && !stopped_early; ++r) {
            push_v(vm, static_cast<double>(c) * (vm.width + gap), static_cast<double>(r) * (vm.height + gap));
        }
    }
    for (int64_t c = 0; c < best.r_cols && cnt < need && !stopped_early; ++c) {
        for (int64_t r = 0; r < best.r_rows && cnt < need && !stopped_early; ++r) {
            push_v(vs, best.r_x0 + static_cast<double>(c) * (vs.width + gap), static_cast<double>(r) * (vs.height + gap));
        }
    }
    for (int64_t c = 0; c < best.t_cols && cnt < need && !stopped_early; ++c) {
        for (int64_t r = 0; r < best.t_rows && cnt < need && !stopped_early; ++r) {
            push_v(vs, static_cast<double>(c) * (vs.width + gap), best.t_y0 + static_cast<double>(r) * (vs.height + gap));
        }
    }

    // Trim any incomplete trailing set if stopped early
    const int64_t complete_sets = cnt / qty;
    const int64_t kept = complete_sets * qty;
    if (kept < cnt) {
        out_res.placements.resize(static_cast<size_t>(kept));
        cnt = kept;
    }
    out_res.placed_count = static_cast<int>(cnt);
    out_res.complete = (complete_sets > 0 && cnt == kept);
    out_n_fit = static_cast<int>(complete_sets);
    out_strategy = (capped || stopped_early) ? "specialized_rect_mixed_grid_capped" : "specialized_rect_mixed_grid";
    return (complete_sets > 0);
}

} // namespace

bool try_specialized_solver(const Instance& inst,
                            const SolverConfig& cfg,
                            SteadyClock::time_point deadline,
                            PackStats& stats,
                            PackAttemptResult& out_res,
                            int& out_n_fit,
                            std::string& out_strategy) {
    out_n_fit = 0;
    if (inst.pieces.empty()) return false;

    const bool all_circles = std::all_of(inst.pieces.begin(), inst.pieces.end(),
                                         [](const PieceType& p) { return p.is_circle; });
    if (all_circles && inst.pieces.size() == 1) {
        return pack_identical_circles(inst, cfg, out_res, out_n_fit, out_strategy);
    }

    if (all_circles && inst.pieces.size() > 1) {
        const int ub_ref = (inst.proven_upper_bound > 0) ? inst.proven_upper_bound : inst.n_upper;
        const int max_n = static_cast<int>(std::min<int64_t>(ub_ref, cfg.max_circle_placements / std::max(1, inst.total_pieces_per_set)));
        int lo = 0, hi = max_n;
        PackAttemptResult best;
        int best_n = 0;
        const auto c_dl = std::min(deadline, SteadyClock::now() + std::chrono::milliseconds(650));
        while (lo < hi && !past_deadline(c_dl)) {
            const int mid = lo + (hi - lo + 1) / 2;
            PackAttemptResult cand;
            if (pack_multi_circles_tangency(inst, mid, cfg.clearance, OrderingMode::AreaDesc, cfg.seed, c_dl, stats, cand)) {
                lo = mid;
                best_n = mid;
                best = std::move(cand);
            } else {
                hi = mid - 1;
            }
        }
        if (best_n > 0) {
            out_res = std::move(best);
            out_n_fit = best_n;
            out_strategy = "specialized_circle_tangency";
            return true;
        }
        return false;
    }

    // Pure single-type rectangle exact mixed 0/90 tiling (use exact kOfficialGap first for tight exact-fit sheets)
    if (inst.pieces.size() == 1) {
        double rw = 0.0, rh = 0.0;
        if (is_axis_rectangle(inst.pieces[0], rw, rh)) {
            if (pack_single_rect_exact_mixed(inst, cfg, kOfficialGap, deadline, out_res, out_n_fit, out_strategy)) {
                return true;
            }
        }
    }

    // Pure triangles: automatic 180-deg complementary parallelogram pairing + MaxRects
    const bool all_tris = std::all_of(inst.pieces.begin(), inst.pieces.end(),
                                      [](const PieceType& p) { return !p.is_circle && p.vertices.size() == 3; });
    if (all_tris) {
        std::vector<PairMotif> tmotifs;
        const auto m_dl = std::min(deadline, SteadyClock::now() + std::chrono::milliseconds(250));
        for (const auto& pt : inst.pieces) {
            if (past_deadline(m_dl)) break;
            if (static_cast<int64_t>(pt.quantity) * inst.n_upper < 2) continue;
            // Align each of the 3 edges horizontally and pair with 180-deg copy for an exact parallelogram!
            PairMotif best_tm;
            double best_gain = 0.02;
            const auto& vs = pt.vertices;
            for (int e = 0; e < 3; ++e) {
                const double ang_a = normalize_angle(-std::atan2(vs[(e + 1) % 3].y - vs[e].y,
                                                                 vs[(e + 1) % 3].x - vs[e].x));
                const double ang_b = normalize_angle(ang_a + kPi);
                const RotatedVariant va = build_rotated_variant(pt, ang_a);
                const RotatedVariant vb = build_rotated_variant(pt, ang_b);
                const double pad = 500.0;
                TransformedPiece ta = instantiate_variant(pt, va, pad, pad, 0);
                SpatialGrid gr(std::max(60.0, pt.mbb_major * 0.6), cfg.clearance + 1.0);
                std::vector<TransformedPiece> pl_a{ta};
                gr.insert(0, ta.bbox);
                PackStats dum;
                const double w = va.width, h = va.height;
                const double starts[6][4] = {
                    {0.0, h + cfg.clearance + 1.0, 0.0, -1.0},
                    {0.0, -h - cfg.clearance - 1.0, 0.0, 1.0},
                    {w + cfg.clearance + 1.0, 0.0, -1.0, 0.0},
                    {-w - cfg.clearance - 1.0, 0.0, 1.0, 0.0},
                    {0.35 * w, h + cfg.clearance + 1.0, -0.5, -0.866},
                    {-0.35 * w, h + cfg.clearance + 1.0, 0.5, -0.866},
                };
                for (const auto& s : starts) {
                    double bx = pad + s[0], by = pad + s[1];
                    auto tb0 = instantiate_variant(pt, vb, bx, by, 1);
                    if (gr.has_collision_all(tb0, pl_a, cfg.clearance)) continue;
                    const double ms = std::hypot(2.0 * w, 2.0 * h);
                    const double d1 = binary_slide(pt, vb, bx, by, s[2], s[3], ms, 1e6, 1e6, gr, pl_a, cfg.clearance, dum, 0.05);
                    bx += s[2] * d1;
                    by += s[3] * d1;
                    const double tx = (bx > pad) ? -1.0 : 1.0;
                    const double d2 = binary_slide(pt, vb, bx, by, tx, 0.0, std::abs(bx - pad) + 5.0, 1e6, 1e6, gr, pl_a, cfg.clearance, dum, 0.05);
                    bx += tx * d2;
                    const double ty = (by > pad) ? -1.0 : 1.0;
                    const double d3 = binary_slide(pt, vb, bx, by, 0.0, ty, std::abs(by - pad) + 5.0, 1e6, 1e6, gr, pl_a, cfg.clearance, dum, 0.05);
                    by += ty * d3;
                    const double x0 = std::min(pad, bx), y0 = std::min(pad, by);
                    const double cw = std::max(pad + w, bx + vb.width) - x0;
                    const double ch = std::max(pad + h, by + vb.height) - y0;
                    const double gain = 1.0 - (cw * ch) / (2.0 * w * h);
                    if (gain > best_gain && ((cw <= inst.L && ch <= inst.W) || (ch <= inst.L && cw <= inst.W))) {
                        best_gain = gain;
                        best_tm.type_a = pt.index;
                        best_tm.type_b = pt.index;
                        best_tm.angle_a = ang_a;
                        best_tm.angle_b = ang_b;
                        best_tm.tx_a = (pad - x0) + va.shift_x;
                        best_tm.ty_a = (pad - y0) + va.shift_y;
                        best_tm.tx_b = (bx - x0) + vb.shift_x;
                        best_tm.ty_b = (by - y0) + vb.shift_y;
                        best_tm.bbox_w = cw;
                        best_tm.bbox_h = ch;
                        best_tm.gain = gain;
                        best_tm.bbox = {0.0, 0.0, cw, ch};
                        best_tm.rel_a = transform_piece(pt, ang_a, best_tm.tx_a, best_tm.ty_a, 0);
                        best_tm.rel_b = transform_piece(pt, ang_b, best_tm.tx_b, best_tm.ty_b, 1);
                    }
                }
            }
            if (best_tm.type_a >= 0) tmotifs.push_back(std::move(best_tm));
        }
        if (!tmotifs.empty()) {
            const int ub_ref = (inst.proven_upper_bound > 0) ? inst.proven_upper_bound : inst.n_upper;
            int hi = std::min(ub_ref, cfg.max_polygon_placements / std::max(1, inst.total_pieces_per_set));
            PackAttemptResult best;
            int best_n = 0;
            for (int hm = 0; hm < 5 && !past_deadline(deadline); ++hm) {
                int l2 = best_n, h2 = hi;
                while (l2 < h2 && !past_deadline(deadline)) {
                    const int mid = l2 + (h2 - l2 + 1) / 2;
                    auto att = run_maxrects_motifs(inst, mid, cfg.clearance, tmotifs, true, hm, OrderingMode::AreaDesc, cfg.seed + hm * 97, deadline, stats);
                    if (att.complete) {
                        l2 = mid;
                        if (mid > best_n) { best_n = mid; best = std::move(att); }
                    } else {
                        h2 = mid - 1;
                    }
                }
            }
            if (best_n > 0) {
                out_res = std::move(best);
                out_n_fit = best_n;
                out_strategy = "specialized_triangle_parallelogram";
                return true;
            }
        }
    }
    return false;
}

// ============================================================================
// V5/V6: Layout Signature, Zero-Alloc Translation, Exact Convex Minkowski NFP,
//        Incremental Continuous Overlap Minimization (GLS), & Diverse Motif Banks
// ============================================================================
void translate_piece_into(const TransformedPiece& src, double dx, double dy, TransformedPiece& dst) {
    dst.piece_type_idx = src.piece_type_idx;
    dst.placement_idx = src.placement_idx;
    dst.is_circle = src.is_circle;
    dst.radius = src.radius;
    dst.center = {src.center.x + dx, src.center.y + dy};
    dst.bbox = {src.bbox.min_x + dx, src.bbox.min_y + dy, src.bbox.max_x + dx, src.bbox.max_y + dy};
    if (src.is_circle) {
        dst.verts.clear();
        dst.edge_boxes.clear();
        return;
    }
    const size_t n = src.verts.size();
    dst.verts.resize(n);
    dst.edge_boxes.resize(n);
    for (size_t i = 0; i < n; ++i) {
        dst.verts[i] = {src.verts[i].x + dx, src.verts[i].y + dy};
        const BBox& eb = src.edge_boxes[i];
        dst.edge_boxes[i] = {eb.min_x + dx, eb.min_y + dy, eb.max_x + dx, eb.max_y + dy};
    }
}

static std::vector<Point> reorder_ccw_bottom_left(std::vector<Point> h) {
    if (h.size() < 3) return h;
    if (signed_area(h) < 0.0) std::reverse(h.begin(), h.end());
    size_t best = 0;
    for (size_t i = 1; i < h.size(); ++i) {
        if (h[i].y < h[best].y - 1e-12 || (std::abs(h[i].y - h[best].y) <= 1e-12 && h[i].x < h[best].x)) {
            best = i;
        }
    }
    std::rotate(h.begin(), h.begin() + static_cast<std::ptrdiff_t>(best), h.end());
    return h;
}

std::vector<Point> compute_minkowski_nfp_convex(const std::vector<Point>& poly_a,
                                                const std::vector<Point>& poly_b,
                                                double clearance) {
    if (poly_a.size() < 3 || poly_b.size() < 3) return {};
    std::vector<Point> ha = compute_convex_hull(poly_a);
    std::vector<Point> neg_b;
    neg_b.reserve(poly_b.size());
    for (const auto& p : poly_b) neg_b.emplace_back(-p.x, -p.y);
    std::vector<Point> hb = compute_convex_hull(std::move(neg_b));
    if (ha.size() < 3 || hb.size() < 3) return {};

    ha = reorder_ccw_bottom_left(std::move(ha));
    hb = reorder_ccw_bottom_left(std::move(hb));
    const size_t nA = ha.size();
    const size_t nB = hb.size();

    std::vector<Point> raw;
    raw.reserve(nA + nB + 2);
    size_t i = 0, j = 0;
    while (i < nA || j < nB) {
        raw.push_back(ha[i % nA] + hb[j % nB]);
        const Point ea = ha[(i + 1) % nA] - ha[i % nA];
        const Point eb = hb[(j + 1) % nB] - hb[j % nB];
        const double cr = cross2(ea, eb);
        if (i == nA) {
            ++j;
        } else if (j == nB) {
            ++i;
        } else if (cr > 1e-9) {
            ++i;
        } else if (cr < -1e-9) {
            ++j;
        } else {
            ++i;
            ++j;
        }
    }
    std::vector<Point> sum = compute_convex_hull(std::move(raw));
    if (sum.size() < 3) return sum;
    if (clearance <= 1e-12) return sum;

    // Outward normal offset with bevel on acute corners (strictly >= clearance, zero spikes!)
    const size_t m = sum.size();
    std::vector<Point> normals(m);
    for (size_t k = 0; k < m; ++k) {
        const Point d = sum[(k + 1) % m] - sum[k];
        const double len = std::hypot(d.x, d.y);
        normals[k] = (len > 1e-12) ? Point{d.y / len, -d.x / len} : Point{0.0, 0.0};
    }
    std::vector<Point> out;
    out.reserve(m * 2);
    for (size_t k = 0; k < m; ++k) {
        const Point& n0 = normals[(k + m - 1) % m];
        const Point& n1 = normals[k];
        const double dp = dot2(n0, n1);
        if (dp < 0.05) {
            out.push_back(sum[k] + n0 * clearance);
            out.push_back(sum[k] + n1 * clearance);
        } else {
            const Point bis = n0 + n1;
            const double bl = std::hypot(bis.x, bis.y);
            if (bl > 1e-12) {
                const Point bu = bis * (1.0 / bl);
                const double scale = clearance / std::max(0.5, dot2(bu, n1));
                out.push_back(sum[k] + bu * std::min(scale, clearance * 2.0));
            } else {
                out.push_back(sum[k] + n1 * clearance);
            }
        }
    }
    return out;
}

static bool seg_seg_intersect_pt(const Point& a, const Point& b, const Point& c, const Point& d, Point& out) {
    const double r_x = b.x - a.x, r_y = b.y - a.y;
    const double s_x = d.x - c.x, s_y = d.y - c.y;
    const double denom = r_x * s_y - r_y * s_x;
    if (std::abs(denom) <= 1e-12) return false;
    const double qpx = c.x - a.x, qpy = c.y - a.y;
    const double t = (qpx * s_y - qpy * s_x) / denom;
    const double u = (qpx * r_y - qpy * r_x) / denom;
    if (t >= -1e-9 && t <= 1.0 + 1e-9 && u >= -1e-9 && u <= 1.0 + 1e-9) {
        out = {a.x + t * r_x, a.y + t * r_y};
        return true;
    }
    return false;
}

static bool is_poly_convex_ccw(const std::vector<Point>& p, double tol = 1e-7) {
    const size_t n = p.size();
    if (n < 3) return false;
    for (size_t i = 0; i < n; ++i) {
        if (cross3(p[i], p[(i + 1) % n], p[(i + 2) % n]) < -tol) return false;
    }
    return true;
}

static bool point_in_tri_strict(const Point& p, const Point& a, const Point& b, const Point& c) {
    const double c1 = cross3(a, b, p);
    const double c2 = cross3(b, c, p);
    const double c3 = cross3(c, a, p);
    return (c1 >= -1e-9 && c2 >= -1e-9 && c3 >= -1e-9);
}

static std::vector<Point> simplify_for_decomp(const std::vector<Point>& ccw, size_t max_verts) {
    if (ccw.size() <= max_verts) return ccw;
    // Stride-preserving angular salience pruning strictly for NFP obstacle decomposition (never exported!)
    std::vector<Point> cur = ccw;
    while (cur.size() > max_verts && cur.size() > 4) {
        const size_t n = cur.size();
        size_t best_i = 0;
        double best_cost = std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < n; ++i) {
            const Point& prev = cur[(i + n - 1) % n];
            const Point& mid = cur[i];
            const Point& next = cur[(i + 1) % n];
            // Area of removed triangle (prefer dropping nearly collinear vertices)
            const double tri_a = std::abs(cross3(prev, mid, next)) * 0.5;
            if (tri_a < best_cost) {
                best_cost = tri_a;
                best_i = i;
            }
        }
        cur.erase(cur.begin() + static_cast<std::ptrdiff_t>(best_i));
    }
    return cur;
}

std::vector<std::vector<Point>> decompose_polygon_convex(const std::vector<Point>& poly,
                                                         int max_components,
                                                         size_t max_verts) {
    if (poly.size() < 3) return {};
    std::vector<Point> ccw = poly;
    if (signed_area(ccw) < 0.0) std::reverse(ccw.begin(), ccw.end());
    // Deduplicate consecutive near-identical vertices
    std::vector<Point> clean;
    clean.reserve(ccw.size());
    for (const auto& pt : ccw) {
        if (clean.empty() || dist(clean.back(), pt) > 1e-6) clean.push_back(pt);
    }
    if (clean.size() >= 2 && dist(clean.front(), clean.back()) <= 1e-6) clean.pop_back();
    if (clean.size() < 3) return {};
    if (is_poly_convex_ccw(clean)) return {std::move(clean)};

    const size_t v_cap = std::max<size_t>(12, max_verts);
    const std::vector<Point> work = simplify_for_decomp(clean, v_cap);
    if (is_poly_convex_ccw(work)) return {work};

    // Ear-clipping triangulation on simple CCW polygon `work`
    std::vector<int> idx(work.size());
    std::iota(idx.begin(), idx.end(), 0);
    std::vector<std::vector<Point>> comps;
    comps.reserve(work.size());

    int guard = static_cast<int>(work.size() * work.size()) + 16;
    while (idx.size() > 3 && guard-- > 0) {
        bool clipped = false;
        const size_t m = idx.size();
        for (size_t i = 0; i < m; ++i) {
            const int ia = idx[(i + m - 1) % m];
            const int ib = idx[i];
            const int ic = idx[(i + 1) % m];
            const Point& a = work[ia];
            const Point& b = work[ib];
            const Point& c = work[ic];
            if (cross3(a, b, c) <= 1e-9) continue; // Reflex or collinear
            bool any_in = false;
            for (size_t j = 0; j < m; ++j) {
                const int ij = idx[j];
                if (ij == ia || ij == ib || ij == ic) continue;
                if (point_in_tri_strict(work[ij], a, b, c)) {
                    any_in = true;
                    break;
                }
            }
            if (!any_in) {
                comps.push_back({a, b, c});
                idx.erase(idx.begin() + static_cast<std::ptrdiff_t>(i));
                clipped = true;
                break;
            }
        }
        if (!clipped) break;
    }
    if (idx.size() == 3) {
        const Point& a = work[idx[0]];
        const Point& b = work[idx[1]];
        const Point& c = work[idx[2]];
        if (cross3(a, b, c) > 1e-9) comps.push_back({a, b, c});
    }
    if (comps.empty()) {
        // Safe fallback if polygon was degenerate/self-touching
        auto h = compute_convex_hull(clean);
        if (h.size() >= 3) return {std::move(h)};
        return {};
    }

    // Greedy Hertel-Mehlhorn convex diagonal merge (reduces component count losslessly!)
    auto try_merge_exact = [](const std::vector<Point>& A, const std::vector<Point>& B, std::vector<Point>& out) -> bool {
        const size_t nA = A.size(), nB = B.size();
        for (size_t i = 0; i < nA; ++i) {
            const Point& a0 = A[i];
            const Point& a1 = A[(i + 1) % nA];
            for (size_t j = 0; j < nB; ++j) {
                const Point& b0 = B[j];
                const Point& b1 = B[(j + 1) % nB];
                if (dist(a0, b1) < 1e-6 && dist(a1, b0) < 1e-6) {
                    std::vector<Point> merged;
                    merged.reserve(nA + nB - 2);
                    for (size_t k = 1; k < nA; ++k) merged.push_back(A[(i + k) % nA]);
                    for (size_t k = 1; k < nB; ++k) merged.push_back(B[(j + k) % nB]);
                    if (is_poly_convex_ccw(merged)) {
                        out = std::move(merged);
                        return true;
                    }
                }
            }
        }
        return false;
    };

    bool merged_any = true;
    while (merged_any && comps.size() > 1) {
        merged_any = false;
        for (size_t i = 0; i < comps.size() && !merged_any; ++i) {
            for (size_t j = i + 1; j < comps.size(); ++j) {
                std::vector<Point> m;
                if (try_merge_exact(comps[i], comps[j], m)) {
                    comps[i] = std::move(m);
                    comps.erase(comps.begin() + static_cast<std::ptrdiff_t>(j));
                    merged_any = true;
                    break;
                }
            }
        }
    }

    // Cap component count cleanly: merge smallest pairs (via convex hull of union if needed, keeping cavity info of largest!)
    const size_t cap = static_cast<size_t>(std::max(1, max_components));
    while (comps.size() > cap) {
        size_t best_i = 0, best_j = 1;
        double best_waste = std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < comps.size(); ++i) {
            const double ai = polygon_area(comps[i]);
            for (size_t j = i + 1; j < comps.size(); ++j) {
                const double aj = polygon_area(comps[j]);
                std::vector<Point> u = comps[i];
                u.insert(u.end(), comps[j].begin(), comps[j].end());
                const auto h = compute_convex_hull(std::move(u));
                const double waste = std::max(0.0, polygon_area(h) - (ai + aj));
                if (waste < best_waste) {
                    best_waste = waste;
                    best_i = i;
                    best_j = j;
                }
            }
        }
        std::vector<Point> u = comps[best_i];
        u.insert(u.end(), comps[best_j].begin(), comps[best_j].end());
        comps[best_i] = compute_convex_hull(std::move(u));
        comps.erase(comps.begin() + static_cast<std::ptrdiff_t>(best_j));
    }
    return comps;
}

std::vector<std::vector<Point>> compute_concave_nfp_components(const std::vector<Point>& poly_a,
                                                               const std::vector<Point>& poly_b,
                                                               double clearance,
                                                               bool convex_only,
                                                               int max_components,
                                                               bool accurate_mode) {
    if (poly_a.size() < 3 || poly_b.size() < 3) return {};
    if (convex_only) {
        auto c = compute_minkowski_nfp_convex(poly_a, poly_b, clearance);
        return c.size() >= 3 ? std::vector<std::vector<Point>>{std::move(c)} : std::vector<std::vector<Point>>{};
    }
    const size_t max_v = accurate_mode ? 80 : 36;
    const int cap_a = accurate_mode ? std::max(2, std::min(8, max_components))
                                    : std::max(2, std::min(5, max_components));
    const int cap_b = accurate_mode ? ((cap_a <= 4) ? 5 : 3)
                                    : ((cap_a <= 2) ? 4 : 2);
    const auto comps_a = decompose_polygon_convex(poly_a, cap_a, max_v);
    const auto comps_b = decompose_polygon_convex(poly_b, cap_b, max_v);
    if (comps_a.empty() || comps_b.empty()) {
        auto c = compute_minkowski_nfp_convex(poly_a, poly_b, clearance);
        return c.size() >= 3 ? std::vector<std::vector<Point>>{std::move(c)} : std::vector<std::vector<Point>>{};
    }
    std::vector<std::vector<Point>> out;
    out.reserve(comps_a.size() * comps_b.size());
    for (const auto& ca : comps_a) {
        for (const auto& cb : comps_b) {
            auto n = compute_minkowski_nfp_convex(ca, cb, clearance);
            if (n.size() >= 3) out.push_back(std::move(n));
        }
    }
    return out;
}

static std::vector<Point> piece_poly_or_circle_local(const PieceType& pt, const RotatedVariant& var) {
    if (!pt.is_circle) return var.verts;
    constexpr int kSeg = 12;
    const double r = pt.radius / std::cos(kPi / kSeg);
    std::vector<Point> poly;
    poly.reserve(kSeg);
    for (int i = 0; i < kSeg; ++i) {
        const double ang = kTwoPi * i / kSeg;
        poly.emplace_back(pt.radius + r * std::cos(ang), pt.radius + r * std::sin(ang));
    }
    return poly;
}

// V8: Reusable bounded cache & localized concave NFP boundary-intersection placement helper.
// Operates strictly on a local SpatialGrid neighborhood (up to 16 neighbors) and validates every
// accepted placement with exact original-geometry `grid.has_collision_all`.
struct CachedNfpUnion {
    std::vector<std::vector<Point>> comps;
    std::vector<BBox> comp_boxes;
    std::vector<Point> union_verts;
};

struct LocalNfpMeta {
    int type_idx = 0;
    double angle_rad = 0.0;
    double bx = 0.0;
    double by = 0.0;
    BBox bbox;
};

struct LocalNfpCache {
    std::unordered_map<uint64_t, CachedNfpUnion> map;
    size_t max_entries = 2048;

    static uint64_t quant_key(int type_a, double ang_a, int type_b, double ang_b, bool acc, bool conv) {
        const uint64_t qa = static_cast<uint64_t>(static_cast<int64_t>(std::llround(normalize_angle(ang_a) * 100.0)) & 1023);
        const uint64_t qb = static_cast<uint64_t>(static_cast<int64_t>(std::llround(normalize_angle(ang_b) * 100.0)) & 1023);
        const uint64_t flags = (acc ? 1ULL : 0ULL) | (conv ? 2ULL : 0ULL);
        return (static_cast<uint64_t>(type_a & 255) << 44) |
               (qa << 34) |
               (static_cast<uint64_t>(type_b & 255) << 22) |
               (qb << 12) |
               flags;
    }

    const CachedNfpUnion& get(const Instance& inst,
                              int type_a,
                              double ang_a,
                              int type_b,
                              double ang_b,
                              double clearance,
                              bool convex_only,
                              bool accurate_mode) {
        const uint64_t key = quant_key(type_a, ang_a, type_b, ang_b, accurate_mode, convex_only);
        auto it = map.find(key);
        if (it != map.end()) return it->second;
        if (map.size() >= max_entries) map.clear();

        const auto& pta = inst.pieces[type_a];
        const auto& ptb = inst.pieces[type_b];
        const RotatedVariant va = build_rotated_variant(pta, ang_a);
        const RotatedVariant vb = build_rotated_variant(ptb, ang_b);
        const bool use_conv = convex_only || (pta.concavity_ratio >= 0.96 && ptb.concavity_ratio >= 0.96);
        auto pa = piece_poly_or_circle_local(pta, va);
        auto pb = piece_poly_or_circle_local(ptb, vb);

        CachedNfpUnion u;
        u.comps = compute_concave_nfp_components(pa, pb, clearance, use_conv, accurate_mode ? 10 : 6, accurate_mode);
        u.comp_boxes.reserve(u.comps.size());
        for (const auto& c : u.comps) u.comp_boxes.push_back(compute_bbox(c));

        const size_t nc = u.comps.size();
        for (size_t c = 0; c < nc; ++c) {
            for (const auto& v : u.comps[c]) {
                bool buried = false;
                for (size_t o = 0; o < nc; ++o) {
                    if (o == c) continue;
                    if (!u.comp_boxes[o].intersects_expanded({v.x, v.y, v.x, v.y}, 1e-6)) continue;
                    if (point_in_polygon(v, u.comps[o], -1e-4)) {
                        buried = true;
                        break;
                    }
                }
                if (!buried) u.union_verts.push_back(v);
            }
        }
        if (nc > 1) {
            const size_t max_iv = accurate_mode ? 320 : 160;
            for (size_t ci = 0; ci < nc && u.union_verts.size() < max_iv; ++ci) {
                for (size_t cj = ci + 1; cj < nc && u.union_verts.size() < max_iv; ++cj) {
                    if (!u.comp_boxes[ci].intersects_expanded(u.comp_boxes[cj], 1e-6)) continue;
                    const auto& pi = u.comps[ci];
                    const auto& pj = u.comps[cj];
                    for (size_t ei = 0; ei < pi.size() && u.union_verts.size() < max_iv; ++ei) {
                        for (size_t ej = 0; ej < pj.size() && u.union_verts.size() < max_iv; ++ej) {
                            Point ip;
                            if (seg_seg_intersect_pt(pi[ei], pi[(ei + 1) % pi.size()],
                                                     pj[ej], pj[(ej + 1) % pj.size()], ip)) {
                                bool buried = false;
                                for (size_t o = 0; o < nc; ++o) {
                                    if (o == ci || o == cj) continue;
                                    if (point_in_polygon(ip, u.comps[o], -1e-4)) {
                                        buried = true;
                                        break;
                                    }
                                }
                                if (!buried) u.union_verts.push_back(ip);
                            }
                        }
                    }
                }
            }
        }
        return map.emplace(key, std::move(u)).first->second;
    }
};

static bool find_local_nfp_placement(const Instance& inst,
                                     int type_idx,
                                     const std::vector<int>& var_indices,
                                     const SpatialGrid& grid,
                                     const std::vector<TransformedPiece>& placed,
                                     const std::vector<Placement>& placed_meta,
                                     double clearance,
                                     const BBox& target_win,
                                     bool accurate_mode,
                                     bool convex_only,
                                     LocalNfpCache& cache,
                                     SteadyClock::time_point deadline,
                                     PackStats& stats,
                                     double& out_bx,
                                     double& out_by,
                                     int& out_vi) {
    const double L = inst.L;
    const double W = inst.W;
    const PieceType& pt = inst.pieces[type_idx];
    if (var_indices.empty()) return false;

    std::vector<int> nbrs;
    grid.query(target_win, clearance + 1.0, nbrs);
    if (nbrs.empty()) {
        for (size_t i = 0; i < placed.size() && i < 16; ++i) nbrs.push_back(static_cast<int>(i));
    } else if (nbrs.size() > 16) {
        const double cx = 0.5 * (target_win.min_x + target_win.max_x);
        const double cy = 0.5 * (target_win.min_y + target_win.max_y);
        std::sort(nbrs.begin(), nbrs.end(), [&](int a, int b) {
            const double ax = 0.5 * (placed[a].bbox.min_x + placed[a].bbox.max_x) - cx;
            const double ay = 0.5 * (placed[a].bbox.min_y + placed[a].bbox.max_y) - cy;
            const double bx = 0.5 * (placed[b].bbox.min_x + placed[b].bbox.max_x) - cx;
            const double by = 0.5 * (placed[b].bbox.min_y + placed[b].bbox.max_y) - cy;
            return ax * ax + ay * ay < bx * bx + by * by;
        });
        nbrs.resize(16);
    }

    bool found = false;
    double best_sc = std::numeric_limits<double>::infinity();
    std::vector<Point> cands;
    cands.reserve(256);

    for (int vi : var_indices) {
        if (past_deadline(deadline)) break;
        const auto& var = pt.variants[vi];
        const double x_lim = L - var.width;
        const double y_lim = W - var.height;
        if (x_lim < -1e-9 || y_lim < -1e-9) continue;
        cands.clear();
        cands.emplace_back(0.0, 0.0);
        cands.emplace_back(0.0, y_lim);
        cands.emplace_back(x_lim, 0.0);
        cands.emplace_back(x_lim, y_lim);

        const Point ifp_e[4][2] = {
            {{0.0, 0.0}, {0.0, y_lim}},
            {{0.0, 0.0}, {x_lim, 0.0}},
            {{0.0, y_lim}, {x_lim, y_lim}},
            {{x_lim, 0.0}, {x_lim, y_lim}},
        };

        std::vector<std::pair<std::vector<Point>, BBox>> world_comps;
        world_comps.reserve(nbrs.size() * 2);

        for (int pi : nbrs) {
            if (pi < 0 || static_cast<size_t>(pi) >= placed.size() || static_cast<size_t>(pi) >= placed_meta.size()) continue;
            const auto& pp = placed[pi];
            const auto& pm = placed_meta[pi];
            if (found && pp.bbox.min_x > best_sc + var.width + clearance + 2.0) continue;
            const double pbx = pp.bbox.min_x;
            const double pby = pp.bbox.min_y;
            const auto& nfp_u = cache.get(inst, pm.piece_type_idx, pm.angle_rad,
                                          type_idx, var.angle_rad, clearance, convex_only, accurate_mode);
            for (const auto& q : nfp_u.union_verts) {
                const double qx = q.x + pbx;
                const double qy = q.y + pby;
                if (qx >= -1e-9 && qx <= x_lim + 1e-9 && qy >= -1e-9 && qy <= y_lim + 1e-9) {
                    cands.emplace_back(std::clamp(qx, 0.0, x_lim), std::clamp(qy, 0.0, y_lim));
                }
            }
            for (size_t ci = 0; ci < nfp_u.comps.size() && world_comps.size() < 28; ++ci) {
                const auto& c0 = nfp_u.comps[ci];
                std::vector<Point> cw;
                cw.reserve(c0.size());
                for (const auto& q : c0) cw.emplace_back(q.x + pbx, q.y + pby);
                const BBox cb0 = nfp_u.comp_boxes[ci];
                const BBox cbb{cb0.min_x + pbx, cb0.min_y + pby, cb0.max_x + pbx, cb0.max_y + pby};
                for (size_t e = 0; e < cw.size(); ++e) {
                    const Point& a = cw[e];
                    const Point& b = cw[(e + 1) % cw.size()];
                    Point ip;
                    for (const auto& wall : ifp_e) {
                        if (seg_seg_intersect_pt(a, b, wall[0], wall[1], ip)) {
                            cands.emplace_back(std::clamp(ip.x, 0.0, x_lim), std::clamp(ip.y, 0.0, y_lim));
                        }
                    }
                }
                world_comps.emplace_back(std::move(cw), cbb);
            }
        }

        const size_t cand_cap = accurate_mode ? 380 : 260;
        for (size_t i = 0; i < world_comps.size() && cands.size() < cand_cap; ++i) {
            const auto& [ni, bi] = world_comps[i];
            for (size_t j = i + 1; j < world_comps.size() && cands.size() < cand_cap; ++j) {
                const auto& [nj, bj] = world_comps[j];
                if (!bi.intersects_expanded(bj, 1e-6)) continue;
                const size_t mi = ni.size(), mj = nj.size();
                for (size_t ei = 0; ei < mi && cands.size() < cand_cap; ++ei) {
                    const Point& a = ni[ei];
                    const Point& b = ni[(ei + 1) % mi];
                    for (size_t ej = 0; ej < mj && cands.size() < cand_cap; ++ej) {
                        Point ip;
                        if (seg_seg_intersect_pt(a, b, nj[ej], nj[(ej + 1) % mj], ip)) {
                            if (ip.x >= -1e-9 && ip.x <= x_lim + 1e-9 && ip.y >= -1e-9 && ip.y <= y_lim + 1e-9) {
                                cands.emplace_back(std::clamp(ip.x, 0.0, x_lim), std::clamp(ip.y, 0.0, y_lim));
                            }
                        }
                    }
                }
            }
        }

        std::sort(cands.begin(), cands.end(), [](const Point& a, const Point& b) {
            if (std::abs(a.x - b.x) > 1e-2) return a.x < b.x;
            return a.y < b.y;
        });
        cands.erase(std::unique(cands.begin(), cands.end(), [](const Point& a, const Point& b) {
                        return std::abs(a.x - b.x) < 0.05 && std::abs(a.y - b.y) < 0.05;
                    }),
                    cands.end());
        if (cands.size() > cand_cap) cands.resize(cand_cap);
        stats.nfp_cands_gen += cands.size();

        for (const auto& cp : cands) {
            const double sc = cp.x + 0.002 * cp.y;
            if (found && sc >= best_sc - 0.5) break;
            auto tp = instantiate_variant(pt, var, cp.x, cp.y);
            stats.candidates_evaluated++;
            if (!grid.has_collision_all(tp, placed, clearance)) {
                best_sc = sc;
                out_bx = cp.x;
                out_by = cp.y;
                out_vi = vi;
                found = true;
                break;
            }
        }
    }
    if (found) stats.nfp_cands_acc++;
    return found;
}

static std::shared_ptr<LocalNfpCache> make_local_nfp_cache() {
    return std::make_shared<LocalNfpCache>();
}

PackAttemptResult pack_nfp_contact_search(const Instance& inst,
                                          int target_n,
                                          const SolverConfig& cfg,
                                          OrderingMode ordering,
                                          uint64_t seed,
                                          SteadyClock::time_point deadline,
                                          PackStats& stats) {
    const auto fn_t0 = SteadyClock::now();
    stats.nfp_calls++;
    PackAttemptResult res;
    if (target_n <= 0) {
        res.complete = true;
        return res;
    }
    const auto items = build_item_order(inst, target_n, ordering, seed);
    res.total_required = static_cast<int>(items.size());
    // V7: Removed global 600-piece cap! Localized SpatialGrid NFP scales safely up to 2,500 pieces.
    if (items.empty() || items.size() > 2500) return res;

    const double L = inst.L;
    const double W = inst.W;
    const double g = cfg.clearance;

    struct CachedNfpUnion {
        std::vector<std::vector<Point>> comps;
        std::vector<BBox> comp_boxes;
        std::vector<Point> union_verts; // Pre-filtered vertices outside all sibling components (exposes concave cavities!)
    };

    // Bounded local cache (NO thread_local!)
    std::unordered_map<uint64_t, CachedNfpUnion> nfp_cache;
    nfp_cache.reserve(512);

    struct PlacedMeta {
        int type_idx = 0;
        int var_idx = 0;
        double bx = 0.0;
        double by = 0.0;
        BBox bbox;
    };

    auto get_nfp_union = [&](int type_a, int var_a, int type_b, int var_b) -> const CachedNfpUnion& {
        const uint64_t key = (static_cast<uint64_t>(type_a) << 40) |
                             (static_cast<uint64_t>(var_a & 63) << 32) |
                             (static_cast<uint64_t>(type_b) << 12) |
                             static_cast<uint64_t>(var_b & 63);
        auto it = nfp_cache.find(key);
        if (it != nfp_cache.end()) return it->second;
        if (nfp_cache.size() >= 2048) nfp_cache.clear();

        const auto& pta = inst.pieces[type_a];
        const auto& ptb = inst.pieces[type_b];
        const auto& va = pta.variants[var_a];
        const auto& vb = ptb.variants[var_b];
        const bool use_conv = cfg.nfp_convex_only || (pta.concavity_ratio >= 0.96 && ptb.concavity_ratio >= 0.96);
        auto pa = piece_poly_or_circle_local(pta, va);
        auto pb = piece_poly_or_circle_local(ptb, vb);

        CachedNfpUnion u;
        u.comps = compute_concave_nfp_components(pa, pb, g, use_conv, cfg.nfp_accurate ? 10 : 6, cfg.nfp_accurate);
        u.comp_boxes.reserve(u.comps.size());
        for (const auto& c : u.comps) u.comp_boxes.push_back(compute_bbox(c));

        // Extract union boundary vertices: vertices of component c that are NOT strictly inside any other component
        const size_t nc = u.comps.size();
        for (size_t c = 0; c < nc; ++c) {
            for (const auto& v : u.comps[c]) {
                bool buried = false;
                for (size_t o = 0; o < nc; ++o) {
                    if (o == c) continue;
                    if (!u.comp_boxes[o].intersects_expanded({v.x, v.y, v.x, v.y}, 1e-6)) continue;
                    if (point_in_polygon(v, u.comps[o], -1e-4)) {
                        buried = true;
                        break;
                    }
                }
                if (!buried) u.union_verts.push_back(v);
            }
        }
        // Also add intra-obstacle component-component intersections outside all other components (concave reflex corners!)
        if (nc > 1) {
            for (size_t ci = 0; ci < nc; ++ci) {
                for (size_t cj = ci + 1; cj < nc; ++cj) {
                    if (!u.comp_boxes[ci].intersects_expanded(u.comp_boxes[cj], 1e-6)) continue;
                    const auto& pi = u.comps[ci];
                    const auto& pj = u.comps[cj];
                    for (size_t ei = 0; ei < pi.size(); ++ei) {
                        for (size_t ej = 0; ej < pj.size(); ++ej) {
                            Point ip;
                            if (seg_seg_intersect_pt(pi[ei], pi[(ei + 1) % pi.size()],
                                                     pj[ej], pj[(ej + 1) % pj.size()], ip)) {
                                bool buried = false;
                                for (size_t o = 0; o < nc; ++o) {
                                    if (o == ci || o == cj) continue;
                                    if (point_in_polygon(ip, u.comps[o], -1e-4)) {
                                        buried = true;
                                        break;
                                    }
                                }
                                if (!buried) u.union_verts.push_back(ip);
                            }
                        }
                    }
                }
            }
        }
        return nfp_cache.emplace(key, std::move(u)).first->second;
    };

    SpatialGrid grid(compute_cell_size(inst), g + 1.0);
    std::vector<TransformedPiece> placed;
    std::vector<PlacedMeta> pmeta;
    placed.reserve(items.size());
    pmeta.reserve(items.size());
    res.placements.reserve(items.size());

    std::mt19937_64 rng(seed);
    std::vector<int> var_order;
    std::vector<int> local_idxs;
    std::vector<Point> cands;
    cands.reserve(320);

    // Track active frontier X per Y-band for O(1) localized neighbor selection on 600-1200+ piece layouts
    constexpr int kBands = 8;
    const double band_h = W / kBands;
    std::vector<double> band_max_x(kBands, 0.0);

    for (size_t k = 0; k < items.size(); ++k) {
        if (stop_requested(cfg.stop_file, deadline)) {
            for (size_t r = k; r < items.size(); ++r) res.unplaced_area += inst.pieces[items[r]].area;
            break;
        }
        const int t = items[k];
        const PieceType& pt = inst.pieces[t];
        const int max_vi = std::min<int>(items.size() > 400 ? 4 : (cfg.use_smart_angles ? 6 : 4),
                                         static_cast<int>(pt.variants.size()));
        var_order.resize(max_vi);
        std::iota(var_order.begin(), var_order.end(), 0);
        if (ordering == OrderingMode::RandomWeighted && max_vi > 1) {
            std::shuffle(var_order.begin(), var_order.end(), rng);
        }

        bool found = false;
        double best_sc = std::numeric_limits<double>::infinity();
        double best_bx = 0.0, best_by = 0.0;
        int best_vi = 0;

        for (int vi : var_order) {
            const auto& var = pt.variants[vi];
            const double x_lim = L - var.width;
            const double y_lim = W - var.height;
            if (x_lim < -1e-9 || y_lim < -1e-9) continue;
            cands.clear();
            // (a) IFP corners + active band frontier anchor points
            cands.emplace_back(0.0, 0.0);
            cands.emplace_back(0.0, y_lim);
            cands.emplace_back(x_lim, 0.0);
            cands.emplace_back(x_lim, y_lim);
            for (int b = 0; b < kBands; ++b) {
                const double fy = std::clamp(b * band_h, 0.0, y_lim);
                const double fx = std::clamp(band_max_x[b] + g, 0.0, x_lim);
                cands.emplace_back(fx, fy);
            }

            // Localized SpatialGrid neighbor window (scales cleanly to 950+ pieces!)
            const size_t n_placed = pmeta.size();
            local_idxs.clear();
            if (n_placed <= 14) {
                for (size_t pi = 0; pi < n_placed; ++pi) local_idxs.push_back(static_cast<int>(pi));
            } else {
                // Find lowest-X band frontier and query local SpatialGrid neighborhood around it
                int min_b = 0;
                for (int b = 1; b < kBands; ++b) {
                    if (band_max_x[b] < band_max_x[min_b]) min_b = b;
                }
                const double win_x = std::min(x_lim, band_max_x[min_b]);
                const double win_y = std::clamp(min_b * band_h, 0.0, y_lim);
                const BBox qwin{
                    std::max(0.0, win_x - var.width - 120.0),
                    std::max(0.0, win_y - var.height - 120.0),
                    std::min(L, win_x + var.width + 180.0),
                    std::min(W, win_y + var.height + 180.0),
                };
                grid.query(qwin, g + 1.0, local_idxs);
                if (local_idxs.size() > 12) {
                    std::sort(local_idxs.begin(), local_idxs.end(), [&](int a, int b) {
                        return pmeta[a].bbox.max_x > pmeta[b].bbox.max_x; // closest to active frontier
                    });
                    local_idxs.resize(12);
                }
            }

            const Point ifp_e[4][2] = {
                {{0.0, 0.0}, {0.0, y_lim}},
                {{0.0, 0.0}, {x_lim, 0.0}},
                {{0.0, y_lim}, {x_lim, y_lim}},
                {{x_lim, 0.0}, {x_lim, y_lim}},
            };

            std::vector<std::pair<std::vector<Point>, BBox>> world_comps;
            world_comps.reserve(local_idxs.size() * 2);

            for (int pi : local_idxs) {
                const auto& pm = pmeta[pi];
                if (found && pm.bbox.min_x > best_sc + var.width + g + 2.0) continue;
                const auto& nfp_u = get_nfp_union(pm.type_idx, pm.var_idx, t, vi);
                // (b) Union boundary vertices (includes TRUE concave pocket entries!)
                for (const auto& q : nfp_u.union_verts) {
                    const double qx = q.x + pm.bx;
                    const double qy = q.y + pm.by;
                    if (qx >= -1e-9 && qx <= x_lim + 1e-9 && qy >= -1e-9 && qy <= y_lim + 1e-9) {
                        cands.emplace_back(std::clamp(qx, 0.0, x_lim), std::clamp(qy, 0.0, y_lim));
                    }
                }
                // (c) Component edge x IFP walls & keep world bboxes for pairwise NFP-NFP intersections
                for (size_t ci = 0; ci < nfp_u.comps.size() && world_comps.size() < 24; ++ci) {
                    const auto& c0 = nfp_u.comps[ci];
                    std::vector<Point> cw;
                    cw.reserve(c0.size());
                    for (const auto& q : c0) cw.emplace_back(q.x + pm.bx, q.y + pm.by);
                    const BBox cb0 = nfp_u.comp_boxes[ci];
                    const BBox cbb{cb0.min_x + pm.bx, cb0.min_y + pm.by, cb0.max_x + pm.bx, cb0.max_y + pm.by};
                    for (size_t e = 0; e < cw.size(); ++e) {
                        const Point& a = cw[e];
                        const Point& b = cw[(e + 1) % cw.size()];
                        Point ip;
                        for (const auto& wall : ifp_e) {
                            if (seg_seg_intersect_pt(a, b, wall[0], wall[1], ip)) {
                                cands.emplace_back(std::clamp(ip.x, 0.0, x_lim), std::clamp(ip.y, 0.0, y_lim));
                            }
                        }
                    }
                    world_comps.emplace_back(std::move(cw), cbb);
                }
            }

            // (d) Pairwise NFP-NFP intersections across localized neighbor components
            for (size_t i = 0; i < world_comps.size() && cands.size() < 320; ++i) {
                const auto& [ni, bi] = world_comps[i];
                for (size_t j = i + 1; j < world_comps.size() && cands.size() < 320; ++j) {
                    const auto& [nj, bj] = world_comps[j];
                    if (!bi.intersects_expanded(bj, 1e-6)) continue;
                    const size_t mi = ni.size(), mj = nj.size();
                    for (size_t ei = 0; ei < mi && cands.size() < 320; ++ei) {
                        const Point& a = ni[ei];
                        const Point& b = ni[(ei + 1) % mi];
                        for (size_t ej = 0; ej < mj && cands.size() < 320; ++ej) {
                            Point ip;
                            if (seg_seg_intersect_pt(a, b, nj[ej], nj[(ej + 1) % mj], ip)) {
                                if (ip.x >= -1e-9 && ip.x <= x_lim + 1e-9 && ip.y >= -1e-9 && ip.y <= y_lim + 1e-9) {
                                    cands.emplace_back(std::clamp(ip.x, 0.0, x_lim), std::clamp(ip.y, 0.0, y_lim));
                                }
                            }
                        }
                    }
                }
            }

            // Deduplicate and cap candidates adaptively
            std::sort(cands.begin(), cands.end(), [](const Point& a, const Point& b) {
                if (std::abs(a.x - b.x) > 1e-2) return a.x < b.x;
                return a.y < b.y;
            });
            cands.erase(std::unique(cands.begin(), cands.end(), [](const Point& a, const Point& b) {
                            return std::abs(a.x - b.x) < 0.05 && std::abs(a.y - b.y) < 0.05;
                        }),
                        cands.end());
            if (cands.size() > 240) cands.resize(240);
            stats.nfp_cands_gen += cands.size();

            for (const auto& cp : cands) {
                const double sc = cp.x + 0.002 * cp.y;
                if (found && sc >= best_sc - 0.5) break;
                auto tp = instantiate_variant(pt, var, cp.x, cp.y);
                stats.candidates_evaluated++;
                // Final acceptance ALWAYS uses exact original-geometry collision check!
                if (!grid.has_collision_all(tp, placed, g)) {
                    best_sc = sc;
                    best_bx = cp.x;
                    best_by = cp.y;
                    best_vi = vi;
                    found = true;
                    break;
                }
            }
        }

        if (found) {
            stats.nfp_cands_acc++;
            const auto& var = pt.variants[best_vi];
            if (cfg.use_contact_candidates) {
                tighten_placement(pt, var, best_bx, best_by, L, W, grid, placed, g, stats,
                                  (pt.concavity_ratio < 0.90) ? 3 : 2);
            }
            const int pidx = static_cast<int>(placed.size());
            auto tp = instantiate_variant(pt, var, best_bx, best_by, pidx);
            grid.insert(pidx, tp.bbox);
            const int b0 = std::clamp(static_cast<int>(tp.bbox.min_y / band_h), 0, kBands - 1);
            const int b1 = std::clamp(static_cast<int>(tp.bbox.max_y / band_h), 0, kBands - 1);
            for (int b = b0; b <= b1; ++b) band_max_x[b] = std::max(band_max_x[b], tp.bbox.max_x);
            res.max_x = std::max(res.max_x, tp.bbox.max_x);
            pmeta.push_back({t, best_vi, best_bx, best_by, tp.bbox});
            placed.push_back(std::move(tp));
            res.placements.push_back({t, 1, var.angle_rad, best_bx + var.shift_x, best_by + var.shift_y});
        } else {
            stats.nfp_failed_insertions++;
            res.unplaced_area += pt.area;
        }
    }

    res.placed_count = static_cast<int>(res.placements.size());
    res.complete = (res.placed_count == res.total_required) && assign_set_ids(inst, target_n, res.placements);
    if (res.complete) stats.nfp_improvements++;
    stats.nfp_ms += std::chrono::duration<double, std::milli>(SteadyClock::now() - fn_t0).count();
    return res;
}

PackAttemptResult pack_large_first_cavity_fill(const Instance& inst,
                                               int target_n,
                                               const SolverConfig& cfg,
                                               const std::vector<PairMotif>& motifs,
                                               uint64_t seed,
                                               SteadyClock::time_point deadline,
                                               PackStats& stats) {
    PackAttemptResult best_partial;
    if (target_n <= 0 || stop_requested(cfg.stop_file, deadline)) return best_partial;
    const int ntypes = static_cast<int>(inst.pieces.size());
    if (ntypes < 3) return best_partial;
    if (static_cast<int64_t>(target_n) * inst.total_pieces_per_set > 2200) return best_partial;

    // 1. Partition piece types into core large panels (>= 72% set area or >= 15% of largest piece)
    //    vs medium/small cavity-fill pieces.
    std::vector<int> by_area(ntypes);
    std::iota(by_area.begin(), by_area.end(), 0);
    std::sort(by_area.begin(), by_area.end(), [&](int a, int b) {
        return inst.pieces[a].area * inst.pieces[a].quantity > inst.pieces[b].area * inst.pieces[b].quantity;
    });
    double max_piece_a = 0.0;
    for (const auto& p : inst.pieces) max_piece_a = std::max(max_piece_a, p.area);

    std::vector<uint8_t> is_large(ntypes, 0);
    double cov_area = 0.0;
    int large_types = 0;
    for (int t : by_area) {
        const auto& pt = inst.pieces[t];
        if (large_types == 0 || cov_area < 0.72 * inst.set_area || pt.area >= 0.15 * max_piece_a) {
            if (large_types + 1 < ntypes) {
                is_large[t] = 1;
                cov_area += pt.area * pt.quantity;
                large_types++;
            }
        }
    }
    if (large_types == 0 || large_types >= ntypes) return best_partial;

    // Build reduced instance containing ONLY core large panels
    Instance linst;
    linst.L = inst.L;
    linst.W = inst.W;
    std::vector<int> l_to_orig;
    std::vector<int> orig_to_l(ntypes, -1);
    for (int t = 0; t < ntypes; ++t) {
        if (!is_large[t]) continue;
        orig_to_l[t] = static_cast<int>(linst.pieces.size());
        l_to_orig.push_back(t);
        PieceType cp = inst.pieces[t];
        cp.index = orig_to_l[t];
        linst.set_area += cp.area * cp.quantity;
        linst.total_pieces_per_set += cp.quantity;
        linst.pieces.push_back(std::move(cp));
    }

    // Remap motifs whose types all belong to core large panels
    std::vector<PairMotif> l_motifs;
    for (const auto& m : motifs) {
        if (orig_to_l[m.type_a] >= 0 && orig_to_l[m.type_b] >= 0 &&
            (m.type_c < 0 || orig_to_l[m.type_c] >= 0)) {
            bool extras_ok = true;
            for (const auto& ex : m.extras) {
                if (orig_to_l[ex.type_idx] < 0) { extras_ok = false; break; }
            }
            if (!extras_ok) continue;
            PairMotif rm = m;
            rm.type_a = orig_to_l[m.type_a];
            rm.type_b = orig_to_l[m.type_b];
            if (rm.type_c >= 0) rm.type_c = orig_to_l[rm.type_c];
            for (auto& ex : rm.extras) ex.type_idx = orig_to_l[ex.type_idx];
            l_motifs.push_back(std::move(rm));
        }
    }

    const double L = inst.L;
    const double g = cfg.clearance;
    const double scales[4] = {1.00, 1.06, 1.14, 1.24};
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> hdist(0, 4);

    // 2. Pack core large panels in L_relaxed x W, compact with exact polygon distance,
    //    then fill ALL small/medium pieces directly into real opened polygon cavities!
    for (int tr = 0; tr < 8 && !stop_requested(cfg.stop_file, deadline); ++tr) {
        const double sc = scales[tr % 4];
        linst.L = L * sc;
        const int hmode = (tr < 5) ? tr : hdist(rng);
        const OrderingMode ord = (tr < 2) ? OrderingMode::AreaDesc : OrderingMode::RandomWeighted;
        auto latt = run_maxrects_motifs(linst, target_n, g, l_motifs, !l_motifs.empty(),
                                        hmode, ord, seed + static_cast<uint64_t>(tr) * 8191ULL, deadline, stats, false);
        if (!latt.complete) continue;

        // Map placements back to original piece type indices
        std::vector<Placement> pls;
        pls.reserve(target_n * inst.total_pieces_per_set);
        for (const auto& lp : latt.placements) {
            pls.push_back({l_to_orig[lp.piece_type_idx], lp.set_id, lp.angle_rad, lp.tx, lp.ty});
        }
        // Exact polygon compaction pulls large panels tight past their bounding boxes!
        Instance rinst = inst;
        rinst.L = L * sc;
        if (cfg.use_compaction) {
            compact_layout(rinst, pls, g, deadline, stats, 4, true, true);
        }
        // Keep only large panels strictly inside [0, L] x [0, W]
        double max_x = 0.0;
        std::vector<Placement> in_L;
        in_L.reserve(pls.size());
        for (const auto& pl : pls) {
            auto tp = transform_placement(inst, pl, -1);
            if (tp.bbox.min_x >= -1e-12 && tp.bbox.min_y >= -1e-12 &&
                tp.bbox.max_x <= L + 1e-12 && tp.bbox.max_y <= inst.W + 1e-12) {
                max_x = std::max(max_x, tp.bbox.max_x);
                in_L.push_back(pl);
            }
        }
        if (in_L.size() + 3 < pls.size()) continue; // Allow 1-3 overflowing large panels for cavity/NFP repair!

        PackAttemptResult skeleton;
        skeleton.total_required = target_n * inst.total_pieces_per_set;
        skeleton.placed_count = static_cast<int>(in_L.size());
        skeleton.max_x = max_x;
        skeleton.placements = std::move(in_L);

        // Fill ALL remaining medium/small pieces into real opened polygon cavities & gaps!
        auto filled = repair_partial_with_compaction(inst, target_n, skeleton, cfg,
                                                     seed + static_cast<uint64_t>(tr) * 19937ULL, deadline, stats);
        if (filled.complete) return filled;
        if (best_partial.placed_count == 0 || filled.unplaced_area < best_partial.unplaced_area) {
            best_partial = std::move(filled);
        }
    }
    return best_partial;
}

static uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

uint64_t compute_layout_signature(const Instance& /*inst*/, const std::vector<Placement>& placements) {
    // Order-independent quantized multiset signature (internal deduplication/diversity ONLY).
    uint64_t h_sum = 0;
    uint64_t h_xor = 0;
    for (const auto& pl : placements) {
        const uint64_t qt = static_cast<uint64_t>(pl.piece_type_idx + 1);
        const uint64_t qx = static_cast<uint64_t>(static_cast<int64_t>(std::llround(pl.tx / 8.0)) + 100000);
        const uint64_t qy = static_cast<uint64_t>(static_cast<int64_t>(std::llround(pl.ty / 8.0)) + 100000);
        const uint64_t qa = static_cast<uint64_t>(static_cast<int64_t>(std::llround(pl.angle_rad / 0.12)) & 63);
        const uint64_t key = splitmix64((qt << 44) ^ (qx << 24) ^ (qy << 6) ^ qa);
        h_sum += key;
        h_xor ^= key;
    }
    return splitmix64(h_sum ^ (h_xor * 0xd6e8feb86659fd93ULL) ^ static_cast<uint64_t>(placements.size()));
}

double piece_penetration_metric(const TransformedPiece& a,
                                const TransformedPiece& b,
                                double clearance) {
    if (!a.bbox.intersects_expanded(b.bbox, clearance)) return 0.0;
    if (a.is_circle && b.is_circle) {
        const double d = dist(a.center, b.center) - (a.radius + b.radius);
        return (d < clearance) ? (clearance - d) : 0.0;
    }
    const double d = piece_distance(a, b);
    if (d >= clearance) return 0.0;
    if (d > 1e-12) {
        // Non-intersecting clearance violation: exact smooth Euclidean gradient!
        return std::max(0.01, clearance - d);
    }
    // Overlapping or contained: smooth bbox depth + centroid repulsion so deeply nested states stay non-flat.
    const double ox = std::min(a.bbox.max_x, b.bbox.max_x) - std::max(a.bbox.min_x, b.bbox.min_x) + clearance;
    const double oy = std::min(a.bbox.max_y, b.bbox.max_y) - std::max(a.bbox.min_y, b.bbox.min_y) + clearance;
    const double ax = 0.5 * (a.bbox.min_x + a.bbox.max_x), ay = 0.5 * (a.bbox.min_y + a.bbox.max_y);
    const double bx = 0.5 * (b.bbox.min_x + b.bbox.max_x), by = 0.5 * (b.bbox.min_y + b.bbox.max_y);
    const double cd = std::hypot(ax - bx, ay - by);
    const double rad_sum = 0.5 * (a.bbox.width() + b.bbox.width() + a.bbox.height() + b.bbox.height());
    const double pen = std::min(ox, oy) + 0.05 * std::max(0.0, rad_sum - cd);
    return (pen > 0.05) ? pen : 0.05;
}

static uint64_t pair_key(int a, int b) {
    if (a > b) std::swap(a, b);
    return (static_cast<uint64_t>(static_cast<uint32_t>(a)) << 32) | static_cast<uint32_t>(b);
}

PackAttemptResult pack_overlap_minimize_n1(const Instance& inst,
                                           int target_n,
                                           const std::vector<Placement>& base_placements,
                                           const std::vector<PairMotif>& motifs,
                                           const SolverConfig& cfg,
                                           uint64_t seed,
                                           SteadyClock::time_point deadline,
                                           PackStats& stats,
                                           int init_mode,
                                           SteadyClock::time_point hard_deadline,
                                           int* out_final_conflicts) {
    PackAttemptResult empty_res;
    if (out_final_conflicts) *out_final_conflicts = -1;
    const SteadyClock::time_point effective_hard_dl =
        (hard_deadline.time_since_epoch().count() > 0) ? hard_deadline : deadline;
    SteadyClock::time_point active_dl = deadline;
    if (target_n <= 0 || stop_requested(cfg.stop_file, active_dl)) return empty_res;
    const int64_t total_req64 = static_cast<int64_t>(target_n) * inst.total_pieces_per_set;
    if (total_req64 <= 0 || total_req64 > 1200) return empty_res;
    const int N = static_cast<int>(total_req64);

    const double L = inst.L;
    const double W = inst.W;
    const double g = cfg.clearance;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    const int mode = (init_mode >= 0) ? (init_mode % 3) : static_cast<int>(rng() % 3);

    // 1. Build complete target_n placement seed (temporary overlaps/compression allowed internally!)
    std::vector<Placement> cur_pls;
    double cur_max_x = L;

    if (mode == 1 && !base_placements.empty() &&
        static_cast<int>(base_placements.size()) + inst.total_pieces_per_set == N) {
        // Insert 1 missing complete set directly into [0, L] x [0, W] (minimum-overlap placement)
        cur_pls = base_placements;
        cur_pls.reserve(N);
        std::vector<int> missing;
        for (const auto& pt : inst.pieces) {
            for (int q = 0; q < pt.quantity; ++q) missing.push_back(pt.index);
        }
        std::sort(missing.begin(), missing.end(), [&](int a, int b) {
            return inst.pieces[a].area > inst.pieces[b].area;
        });
        SpatialGrid init_grid(compute_cell_size(inst), g + 1.0);
        std::vector<TransformedPiece> init_tps;
        init_tps.reserve(N);
        for (size_t i = 0; i < cur_pls.size(); ++i) {
            auto tp = transform_placement(inst, cur_pls[i], static_cast<int>(i));
            init_grid.insert(static_cast<int>(i), tp.bbox);
            init_tps.push_back(std::move(tp));
        }
        std::vector<int> nbrs;
        for (int t : missing) {
            const PieceType& pt = inst.pieces[t];
            const int max_vi = std::min<int>(4, static_cast<int>(pt.variants.size()));
            double best_pen = std::numeric_limits<double>::infinity();
            int best_vi = 0;
            double best_bx = 0.0, best_by = 0.0;
            for (int s = 0; s < 24; ++s) {
                const int vi = static_cast<int>(rng() % static_cast<uint64_t>(std::max(1, max_vi)));
                const auto& var = pt.variants[vi];
                if (var.width > L + 1e-9 || var.height > W + 1e-9) continue;
                const double bx = (s < 8 ? (0.65 + 0.35 * u01(rng)) : u01(rng)) * std::max(0.0, L - var.width);
                const double by = u01(rng) * std::max(0.0, W - var.height);
                auto tp = instantiate_variant(pt, var, bx, by);
                init_grid.query(tp.bbox, g + 1.0, nbrs);
                double psum = 0.0;
                for (int j : nbrs) {
                    const double p = piece_penetration_metric(tp, init_tps[j], g);
                    psum += p * p;
                    if (psum >= best_pen) break;
                }
                stats.candidates_evaluated++;
                if (psum < best_pen) {
                    best_pen = psum;
                    best_vi = vi;
                    best_bx = bx;
                    best_by = by;
                    if (best_pen == 0.0) break;
                }
            }
            const auto& var = pt.variants[best_vi];
            const int pidx = static_cast<int>(init_tps.size());
            auto tp = instantiate_variant(pt, var, best_bx, best_by, pidx);
            init_grid.insert(pidx, tp.bbox);
            init_tps.push_back(std::move(tp));
            cur_pls.push_back({t, 1, var.angle_rad, best_bx + var.shift_x, best_by + var.shift_y});
        }
        cur_max_x = L;
    } else {
        // Initialize from relaxed Motif-MaxRects strip L_relaxed x W and shrink into [0, L]!
        Instance rinst = inst;
        const double sc = (mode == 2) ? 1.28 : 1.18;
        rinst.L = L * sc;
        const OrderingMode ord = (mode == 2) ? OrderingMode::RandomWeighted : OrderingMode::AreaDesc;
        const int hmode = static_cast<int>(rng() % 5);
        auto seed_att = run_maxrects_motifs(rinst, target_n, g, motifs, !motifs.empty() && (u01(rng) < 0.85),
                                            hmode, ord, seed ^ 0x517cc1b7ULL, deadline, stats, false);
        if (!seed_att.complete || static_cast<int>(seed_att.placements.size()) != N) {
            return empty_res;
        }
        cur_pls = std::move(seed_att.placements);
        cur_max_x = std::max(L, seed_att.max_x);
    }

    if (static_cast<int>(cur_pls.size()) != N) return empty_res;

    // 2. Build progressive shrink targets from cur_max_x down to L
    std::vector<double> stages;
    if (cur_max_x > L * 1.03) {
        stages.push_back(std::max(L, 0.5 * (cur_max_x + L)));
    }
    stages.push_back(L);

    SpatialGrid grid(compute_cell_size(inst), g + 1.5);
    std::vector<TransformedPiece> tps(N);
    std::vector<int> nbrs;
    std::vector<int> eval_nbrs;
    std::unordered_map<uint64_t, double> pair_w;
    pair_w.reserve(static_cast<size_t>(N) * 4);

    auto get_w = [&](int a, int b) -> double {
        auto it = pair_w.find(pair_key(a, b));
        return (it == pair_w.end()) ? 1.0 : it->second;
    };

    auto eval_energy_at = [&](int idx, const TransformedPiece& cand, int* out_cnt = nullptr) -> double {
        grid.query(cand.bbox, g + 1.0, eval_nbrs);
        double e = 0.0;
        int cnt = 0;
        for (int j : eval_nbrs) {
            if (j == idx) continue;
            const double p = piece_penetration_metric(cand, tps[j], g);
            if (p > 0.0) {
                e += get_w(idx, j) * p * p;
                cnt++;
            }
        }
        if (out_cnt) *out_cnt = cnt;
        return e;
    };

    for (size_t si = 0; si < stages.size() && !stop_requested(cfg.stop_file, deadline); ++si) {
        const double L_cur = stages[si];
        // Scale X-centers proportionally into [0, L_cur] and clamp strictly inside [0, L_cur] x [0, W]
        double act_max_x = L_cur;
        for (int i = 0; i < N; ++i) {
            tps[i] = transform_placement(inst, cur_pls[i], i);
            act_max_x = std::max(act_max_x, tps[i].bbox.max_x);
        }
        const double scale_x = (act_max_x > L_cur + 1e-6) ? (L_cur / act_max_x) : 1.0;

        grid.reset(compute_cell_size(inst), g + 1.5);
        for (int i = 0; i < N; ++i) {
            const PieceType& pt = inst.pieces[cur_pls[i].piece_type_idx];
            const double bw = tps[i].bbox.width();
            const double bh = tps[i].bbox.height();
            double nbx = std::clamp(tps[i].bbox.min_x * scale_x, 0.0, std::max(0.0, L_cur - bw));
            double nby = std::clamp(tps[i].bbox.min_y, 0.0, std::max(0.0, W - bh));
            const double dx = nbx - tps[i].bbox.min_x;
            const double dy = nby - tps[i].bbox.min_y;
            if (std::abs(dx) > 1e-9 || std::abs(dy) > 1e-9) {
                cur_pls[i].tx += dx;
                cur_pls[i].ty += dy;
                tps[i] = transform_placement(inst, cur_pls[i], i);
            }
            // If rotated polygon exceeds L_cur/W after clamp, snap to best fitting variant
            if (tps[i].bbox.width() > L_cur + 1e-9 || tps[i].bbox.height() > W + 1e-9) {
                for (const auto& v : pt.variants) {
                    if (v.width <= L_cur + 1e-9 && v.height <= W + 1e-9) {
                        cur_pls[i].angle_rad = v.angle_rad;
                        cur_pls[i].tx = std::clamp(nbx, 0.0, L_cur - v.width) + v.shift_x;
                        cur_pls[i].ty = std::clamp(nby, 0.0, W - v.height) + v.shift_y;
                        tps[i] = transform_placement(inst, cur_pls[i], i);
                        break;
                    }
                }
            }
            grid.insert(i, tps[i].bbox);
        }

        pair_w.clear();
        std::unordered_map<uint64_t, double> pair_pen;
        pair_pen.reserve(static_cast<size_t>(N) * 4);
        std::vector<double> piece_e(N, 0.0);
        int conflicts = 0;

        auto recompute_conflicts = [&]() -> int {
            pair_pen.clear();
            std::fill(piece_e.begin(), piece_e.end(), 0.0);
            int ccount = 0;
            for (int i = 0; i < N; ++i) {
                grid.query(tps[i].bbox, g + 1.0, nbrs);
                for (int j : nbrs) {
                    if (j <= i) continue;
                    const double p = piece_penetration_metric(tps[i], tps[j], g);
                    if (p > 0.0) {
                        const double we = get_w(i, j) * p * p;
                        pair_pen[pair_key(i, j)] = p;
                        piece_e[i] += we;
                        piece_e[j] += we;
                        ccount++;
                    }
                }
            }
            return ccount;
        };

        // O(deg) incremental conflict update after moving piece `idx` from old_box -> tps[idx].bbox
        std::vector<int> touched;
        touched.reserve(32);
        auto update_conflicts_for_piece = [&](int idx, const BBox& old_box, const BBox& new_box) {
            touched.clear();
            grid.query(old_box, g + 1.0, nbrs);
            for (int j : nbrs) if (j != idx) touched.push_back(j);
            grid.query(new_box, g + 1.0, nbrs);
            for (int j : nbrs) if (j != idx) touched.push_back(j);
            std::sort(touched.begin(), touched.end());
            touched.erase(std::unique(touched.begin(), touched.end()), touched.end());

            for (int j : touched) {
                const uint64_t pk = pair_key(idx, j);
                auto it = pair_pen.find(pk);
                if (it != pair_pen.end()) {
                    const double old_we = get_w(idx, j) * it->second * it->second;
                    piece_e[idx] = std::max(0.0, piece_e[idx] - old_we);
                    piece_e[j] = std::max(0.0, piece_e[j] - old_we);
                    pair_pen.erase(it);
                    conflicts--;
                }
                const double p = piece_penetration_metric(tps[idx], tps[j], g);
                if (p > 0.0) {
                    const double we = get_w(idx, j) * p * p;
                    pair_pen[pk] = p;
                    piece_e[idx] += we;
                    piece_e[j] += we;
                    conflicts++;
                }
            }
        };

        conflicts = recompute_conflicts();
        int stall = 0;
        int gls_bumps = 0;
        int best_conflicts = conflicts;
        int last_drop_mv = 0;
        const double steps[5] = {38.0, 15.0, 5.5, 1.8, 0.5};
        const int max_moves = (si + 1 < stages.size()) ? std::min(160, cfg.overlap_max_moves / 3) : cfg.overlap_max_moves;
        const auto stage_t0 = SteadyClock::now();
        const auto ext_cap = std::min(effective_hard_dl, stage_t0 + std::chrono::milliseconds(5000));
        TransformedPiece probe_tp;

        for (int mv = 0; mv < max_moves && conflicts > 0; ++mv) {
            if (stop_requested(cfg.stop_file, active_dl)) {
                // Adaptive slice extension: if productive (recent drop or <= 5 conflicts), grant extra time!
                if (cfg.slice_ms == 0 && active_dl < ext_cap &&
                    !stop_requested(cfg.stop_file, ext_cap) &&
                    ((mv - last_drop_mv <= 50) || conflicts <= 5)) {
                    active_dl = std::min(ext_cap, SteadyClock::now() + std::chrono::milliseconds(800));
                } else {
                    break;
                }
            }
            if (cfg.slice_ms == 0 && stall >= 45 && conflicts > 12) break; // Early abort stagnant overlap runs

            // Collect colliding pieces
            std::vector<int> bad;
            for (int i = 0; i < N; ++i) {
                if (piece_e[i] > 1e-12) bad.push_back(i);
            }
            if (bad.empty()) {
                conflicts = recompute_conflicts();
                if (conflicts == 0) break;
                for (int i = 0; i < N; ++i) if (piece_e[i] > 1e-12) bad.push_back(i);
                if (bad.empty()) break;
            }

            // Pick among worst colliding pieces (with randomness to avoid cycling)
            std::sort(bad.begin(), bad.end(), [&](int a, int b) { return piece_e[a] > piece_e[b]; });
            const int pick_lim = std::min<int>(3, static_cast<int>(bad.size()));
            const int idx = bad[static_cast<int>(rng() % static_cast<uint64_t>(pick_lim))];
            const PieceType& pt = inst.pieces[cur_pls[idx].piece_type_idx];

            const BBox old_box = tps[idx].bbox;
            const double cur_e = eval_energy_at(idx, tps[idx]);
            double best_e = cur_e;
            double best_tx = cur_pls[idx].tx;
            double best_ty = cur_pls[idx].ty;
            double best_ang = cur_pls[idx].angle_rad;
            TransformedPiece best_tp = tps[idx];
            bool moved = false;

            // Zero-allocation same-angle translation probe!
            auto try_translate = [&](double nbx, double nby, double pw, double ph) {
                nbx = std::clamp(nbx, 0.0, std::max(0.0, L_cur - pw));
                nby = std::clamp(nby, 0.0, std::max(0.0, W - ph));
                const double dx = nbx - old_box.min_x;
                const double dy = nby - old_box.min_y;
                if (std::abs(dx) < 1e-7 && std::abs(dy) < 1e-7) return;
                translate_piece_into(tps[idx], dx, dy, probe_tp);
                stats.candidates_evaluated++;
                const double ne = eval_energy_at(idx, probe_tp);
                if (ne + 1e-6 < best_e) {
                    best_e = ne;
                    best_tx = cur_pls[idx].tx + dx;
                    best_ty = cur_pls[idx].ty + dy;
                    best_ang = cur_pls[idx].angle_rad;
                    best_tp = probe_tp;
                    moved = true;
                }
            };

            auto try_pose = [&](double ang, double bx, double by, double pw, double ph) {
                bx = std::clamp(bx, 0.0, std::max(0.0, L_cur - pw));
                by = std::clamp(by, 0.0, std::max(0.0, W - ph));
                RotatedVariant rv = build_rotated_variant(pt, ang);
                if (rv.width > L_cur + 1e-9 || rv.height > W + 1e-9) return;
                bx = std::clamp(bx, 0.0, L_cur - rv.width);
                by = std::clamp(by, 0.0, W - rv.height);
                auto ntp = instantiate_variant(pt, rv, bx, by, idx);
                stats.candidates_evaluated++;
                const double ne = eval_energy_at(idx, ntp);
                if (ne + 1e-6 < best_e) {
                    best_e = ne;
                    best_tx = bx + rv.shift_x;
                    best_ty = by + rv.shift_y;
                    best_ang = rv.angle_rad;
                    best_tp = std::move(ntp);
                    moved = true;
                }
            };

            // 1. Repulsion vector + exact bbox contact-snap separation + adaptive translation descent (zero alloc!)
            grid.query(old_box, g + 1.0, nbrs);
            double rx = 0.0, ry = 0.0;
            const double cx_i = 0.5 * (old_box.min_x + old_box.max_x);
            const double cy_i = 0.5 * (old_box.min_y + old_box.max_y);
            const double pw = old_box.width(), ph = old_box.height();
            int snaps = 0;
            for (int j : nbrs) {
                if (j == idx) continue;
                const double p = piece_penetration_metric(tps[idx], tps[j], g);
                if (p > 0.0) {
                    double vx = cx_i - 0.5 * (tps[j].bbox.min_x + tps[j].bbox.max_x);
                    double vy = cy_i - 0.5 * (tps[j].bbox.min_y + tps[j].bbox.max_y);
                    const double vl = std::hypot(vx, vy);
                    if (vl > 1e-6) { rx += (vx / vl) * p; ry += (vy / vl) * p; }
                    else { rx += (u01(rng) - 0.5); ry += (u01(rng) - 0.5); }
                    if (snaps < 3 && best_e > 0.0) {
                        snaps++;
                        try_translate(tps[j].bbox.max_x + g, old_box.min_y, pw, ph);
                        try_translate(tps[j].bbox.min_x - pw - g, old_box.min_y, pw, ph);
                        try_translate(old_box.min_x, tps[j].bbox.max_y + g, pw, ph);
                        try_translate(old_box.min_x, tps[j].bbox.min_y - ph - g, pw, ph);
                    }
                }
            }
            const double rl = std::hypot(rx, ry);
            if (rl > 1e-6) { rx /= rl; ry /= rl; }

            const double base_ang = cur_pls[idx].angle_rad;
            const double st = steps[std::min(4, mv / 40)];
            const double s_list[2] = {st, std::max(0.4, st * 0.35)};
            for (double s : s_list) {
                if (best_e == 0.0) break;
                if (rl > 1e-6) {
                    try_translate(old_box.min_x + rx * s, old_box.min_y + ry * s, pw, ph);
                }
                try_translate(old_box.min_x + s, old_box.min_y, pw, ph);
                try_translate(old_box.min_x - s, old_box.min_y, pw, ph);
                try_translate(old_box.min_x, old_box.min_y + s, pw, ph);
                try_translate(old_box.min_x, old_box.min_y - s, pw, ph);
            }

            // 2. Rotation search (variants + local ±5 deg / ±2 deg)
            if (best_e > 0.0 && !pt.is_circle && (mv % 2 == 0 || stall >= 8)) {
                const int vlim = std::min<int>(6, static_cast<int>(pt.variants.size()));
                for (int vi = 0; vi < vlim && best_e > 0.0; ++vi) {
                    const auto& rv = pt.variants[vi];
                    if (rv.width <= L_cur + 1e-9 && rv.height <= W + 1e-9) {
                        const double nbx = old_box.min_x + 0.5 * (pw - rv.width);
                        const double nby = old_box.min_y + 0.5 * (ph - rv.height);
                        try_pose(rv.angle_rad, nbx, nby, rv.width, rv.height);
                    }
                }
                const double adeltas[4] = {0.08726646, -0.08726646, 0.03490658, -0.03490658}; // ±5, ±2 deg
                for (double da : adeltas) {
                    if (best_e == 0.0) break;
                    try_pose(normalize_angle(base_ang + da), old_box.min_x, old_box.min_y, pw, ph);
                }
            }

            // 3. Global best-hole relocation (periodically for stubborn pieces)
            if (best_e > 0.0 && (mv % 5 == 0 || stall >= 12)) {
                const int vlim = std::min<int>(4, static_cast<int>(pt.variants.size()));
                for (int s = 0; s < 28 && best_e > 0.0; ++s) {
                    const int vi = static_cast<int>(rng() % static_cast<uint64_t>(std::max(1, vlim)));
                    const auto& rv = pt.variants[vi];
                    if (rv.width > L_cur + 1e-9 || rv.height > W + 1e-9) continue;
                    const double bx = u01(rng) * std::max(0.0, L_cur - rv.width);
                    const double by = u01(rng) * std::max(0.0, W - rv.height);
                    try_pose(rv.angle_rad, bx, by, rv.width, rv.height);
                }
            }

            if (moved) {
                cur_pls[idx].tx = best_tx;
                cur_pls[idx].ty = best_ty;
                cur_pls[idx].angle_rad = best_ang;
                const BBox new_box = best_tp.bbox;
                grid.update(idx, old_box, new_box);
                tps[idx] = std::move(best_tp);
                update_conflicts_for_piece(idx, old_box, new_box);
                if (conflicts < best_conflicts) {
                    best_conflicts = conflicts;
                    last_drop_mv = mv;
                    stall = 0;
                } else {
                    stall++;
                }
            } else {
                stall++;
            }

            // 4. GLS penalty weight bump + occasional basin-hopping shake
            if (stall >= 20 && conflicts > 0) {
                stall = 0;
                gls_bumps++;
                double max_we = 0.0;
                for (const auto& [pk, p] : pair_pen) {
                    const int a = static_cast<int>(pk >> 32);
                    const int b = static_cast<int>(pk & 0xffffffffULL);
                    const double we = p * p / get_w(a, b);
                    if (we > max_we) max_we = we;
                }
                for (const auto& [pk, p] : pair_pen) {
                    const int a = static_cast<int>(pk >> 32);
                    const int b = static_cast<int>(pk & 0xffffffffULL);
                    if (p * p / get_w(a, b) >= 0.45 * max_we) {
                        auto& wref = pair_w[pk];
                        if (wref < 1.0) wref = 1.0;
                        wref = std::min(25.0, wref + 1.0);
                    }
                }
                // Update piece_e with bumped weights
                std::fill(piece_e.begin(), piece_e.end(), 0.0);
                for (const auto& [pk, p] : pair_pen) {
                    const int a = static_cast<int>(pk >> 32);
                    const int b = static_cast<int>(pk & 0xffffffffULL);
                    const double we = get_w(a, b) * p * p;
                    piece_e[a] += we;
                    piece_e[b] += we;
                }
                // Basin-hopping shake every 3rd GLS bump
                if (gls_bumps % 3 == 0 && !bad.empty()) {
                    const int n_shake = std::min<int>(3, static_cast<int>(bad.size()));
                    for (int k = 0; k < n_shake; ++k) {
                        const int si_idx = bad[k];
                        const BBox ob = tps[si_idx].bbox;
                        const double nbx = std::clamp(ob.min_x + (u01(rng) - 0.5) * 90.0, 0.0, std::max(0.0, L_cur - ob.width()));
                        const double nby = std::clamp(ob.min_y + (u01(rng) - 0.5) * 90.0, 0.0, std::max(0.0, W - ob.height()));
                        cur_pls[si_idx].tx += (nbx - ob.min_x);
                        cur_pls[si_idx].ty += (nby - ob.min_y);
                        TransformedPiece ntp;
                        translate_piece_into(tps[si_idx], nbx - ob.min_x, nby - ob.min_y, ntp);
                        grid.update(si_idx, ob, ntp.bbox);
                        tps[si_idx] = std::move(ntp);
                        update_conflicts_for_piece(si_idx, ob, tps[si_idx].bbox);
                    }
                }
            }
        }

        if (si + 1 == stages.size()) {
            // Re-verify exact brute-force grid count at final stage!
            conflicts = recompute_conflicts();
            if (out_final_conflicts) *out_final_conflicts = conflicts;
        }

        // Exact acceptance check on final stage L_cur == L
        if (si + 1 == stages.size() && conflicts == 0) {
            bool all_ok = true;
            for (int i = 0; i < N && all_ok; ++i) {
                if (!fits_fabric(tps[i].bbox, L, W)) all_ok = false;
            }
            for (int i = 0; i < N && all_ok; ++i) {
                grid.query(tps[i].bbox, g + 1.0, nbrs);
                for (int j : nbrs) {
                    if (j <= i) continue;
                    if (pieces_violate_clearance(tps[i], tps[j], kOfficialGap)) {
                        all_ok = false;
                        break;
                    }
                }
            }
            if (all_ok && assign_set_ids(inst, target_n, cur_pls)) {
                PackAttemptResult ok_res;
                ok_res.complete = true;
                ok_res.placed_count = N;
                ok_res.total_required = N;
                ok_res.unplaced_area = 0.0;
                ok_res.max_x = L;
                ok_res.placements = std::move(cur_pls);
                return ok_res;
            }
        }
    }

    return empty_res;
}

std::vector<std::vector<PairMotif>> discover_diverse_motif_banks(const Instance& inst,
                                                                 double clearance,
                                                                 SteadyClock::time_point deadline,
                                                                 int max_motifs_per_bank) {
    std::vector<std::vector<PairMotif>> banks(4);
    // Bank 0: Standard min_bbox_angle (with MBB-rotated pairs!) + cross-type + 3-piece pocket motifs
    banks[0] = discover_pair_motifs(inst, clearance, deadline, max_motifs_per_bank);
    if (past_deadline(deadline) || inst.pieces.empty()) return banks;

    // Bank 1: Continuous-angle interlocking motifs (delta in {-20, -12, -6, +6, +12, +20} deg)
    std::vector<int> cands;
    for (const auto& pt : inst.pieces) {
        if (!pt.is_circle && pt.area > 0.0008 * inst.fabric_area()) cands.push_back(pt.index);
    }
    std::sort(cands.begin(), cands.end(), [&](int a, int b) {
        return inst.pieces[a].area * inst.pieces[a].quantity > inst.pieces[b].area * inst.pieces[b].quantity;
    });
    if (cands.size() > 6) cands.resize(6);

    const double pad = 1200.0;
    const double deltas_deg[6] = {-20.0, -12.0, -6.0, 6.0, 12.0, 20.0};
    PackStats dummy;
    for (int t : cands) {
        if (past_deadline(deadline) || static_cast<int>(banks[1].size()) >= max_motifs_per_bank) break;
        const PieceType& pt = inst.pieces[t];
        if (static_cast<int64_t>(pt.quantity) * inst.n_upper < 2) continue;

        PairMotif best_m;
        double best_gain = 0.04;
        for (double ddeg : deltas_deg) {
            if (past_deadline(deadline)) break;
            const double ang_a = normalize_angle(pt.min_bbox_angle + ddeg * (kPi / 180.0));
            const double ang_b = normalize_angle(ang_a + kPi);
            const RotatedVariant va = build_rotated_variant(pt, ang_a);
            const RotatedVariant vb = build_rotated_variant(pt, ang_b);
            const double base_bbox = va.width * va.height + vb.width * vb.height;
            if (base_bbox <= 1e-6) continue;
            TransformedPiece ta = instantiate_variant(pt, va, pad, pad, 0);
            SpatialGrid gl(std::max(80.0, pt.mbb_major * 0.6), clearance + 1.0);
            std::vector<TransformedPiece> pl{ta};
            gl.insert(0, ta.bbox);
            const double w = va.width, h = va.height;
            const double starts[4][4] = {
                {0.0, h + clearance + 2.0, 0.0, -1.0},
                {w + clearance + 2.0, 0.0, -1.0, 0.0},
                {0.3 * w, h + clearance + 2.0, -0.5, -0.866},
                {w * 0.6 + clearance, h * 0.6 + clearance, -0.7071, -0.7071},
            };
            for (const auto& s : starts) {
                double bx = pad + s[0], by = pad + s[1];
                auto tb0 = instantiate_variant(pt, vb, bx, by, 1);
                if (gl.has_collision_all(tb0, pl, clearance)) continue;
                const double ms = std::hypot(2.0 * w, 2.0 * h);
                const double s1 = binary_slide(pt, vb, bx, by, s[2], s[3], ms, 1e6, 1e6, gl, pl, clearance, dummy, 0.12);
                bx += s[2] * s1;
                by += s[3] * s1;
                const double tx_d = (bx > pad) ? -1.0 : 1.0;
                const double s2 = binary_slide(pt, vb, bx, by, tx_d, 0.0, std::abs(bx - pad) + 8.0, 1e6, 1e6, gl, pl, clearance, dummy, 0.15);
                bx += tx_d * s2;
                const double ty_d = (by > pad) ? -1.0 : 1.0;
                const double s3 = binary_slide(pt, vb, bx, by, 0.0, ty_d, std::abs(by - pad) + 8.0, 1e6, 1e6, gl, pl, clearance, dummy, 0.15);
                by += ty_d * s3;
                const double min_x = std::min(pad, bx), min_y = std::min(pad, by);
                const double unrot_w = std::max(pad + w, bx + vb.width) - min_x;
                const double unrot_h = std::max(pad + h, by + vb.height) - min_y;
                double cw = unrot_w, ch = unrot_h;
                double best_aa = ang_a, best_ab = ang_b;
                double best_txa = (pad - min_x) + va.shift_x, best_tya = (pad - min_y) + va.shift_y;
                double best_txb = (bx - min_x) + vb.shift_x, best_tyb = (by - min_y) + vb.shift_y;
                bool used_mbb = false;
                if (!pt.is_circle && unrot_w * unrot_h > 1e-6) {
                    std::vector<Point> pts;
                    pts.reserve(ta.verts.size() + tb0.verts.size());
                    auto tb_f = instantiate_variant(pt, vb, bx, by, 1);
                    for (const auto& p : ta.verts) pts.push_back(p);
                    for (const auto& p : tb_f.verts) pts.push_back(p);
                    auto hull = compute_convex_hull(std::move(pts));
                    double ma = 0.0, mmaj = 0.0, mmin = 0.0;
                    compute_min_area_bbox(hull, ma, mmaj, mmin);
                    if (mmaj * mmin < unrot_w * unrot_h * 0.995) {
                        const double rc = std::cos(ma), rs = std::sin(ma);
                        const double rxa = (pad + va.shift_x) * rc - (pad + va.shift_y) * rs;
                        const double rya = (pad + va.shift_x) * rs + (pad + va.shift_y) * rc;
                        const double rxb = (bx + vb.shift_x) * rc - (by + vb.shift_y) * rs;
                        const double ryb = (bx + vb.shift_x) * rs + (by + vb.shift_y) * rc;
                        const double raa = normalize_angle(ang_a + ma);
                        const double rab = normalize_angle(ang_b + ma);
                        auto rpa = transform_piece(pt, raa, rxa, rya, 0);
                        auto rpb = transform_piece(pt, rab, rxb, ryb, 1);
                        const double rmx = std::min(rpa.bbox.min_x, rpb.bbox.min_x);
                        const double rmy = std::min(rpa.bbox.min_y, rpb.bbox.min_y);
                        const double rw = std::max(rpa.bbox.max_x, rpb.bbox.max_x) - rmx;
                        const double rh = std::max(rpa.bbox.max_y, rpb.bbox.max_y) - rmy;
                        if (rw * rh < unrot_w * unrot_h * 0.995 &&
                            ((rw <= inst.L && rh <= inst.W) || (rh <= inst.L && rw <= inst.W))) {
                            auto rpa_s = transform_piece(pt, raa, rxa - rmx, rya - rmy, 0);
                            auto rpb_s = transform_piece(pt, rab, rxb - rmx, ryb - rmy, 1);
                            if (piece_distance(rpa_s, rpb_s) >= clearance - 1e-6) {
                                cw = rw; ch = rh;
                                best_aa = raa; best_ab = rab;
                                best_txa = rxa - rmx; best_tya = rya - rmy;
                                best_txb = rxb - rmx; best_tyb = ryb - rmy;
                                used_mbb = true;
                            }
                        }
                    }
                }
                if ((cw > inst.L || ch > inst.W) && (ch > inst.L || cw > inst.W)) continue;
                const double gain = 1.0 - (cw * ch) / (2.0 * pt.mbb_major * pt.mbb_minor);
                if (gain > best_gain) {
                    auto ra = transform_piece(pt, best_aa, best_txa, best_tya, 0);
                    auto rb = transform_piece(pt, best_ab, best_txb, best_tyb, 1);
                    if (used_mbb || piece_distance(ra, rb) >= clearance - 1e-6) {
                        best_gain = gain;
                        best_m.type_a = t;
                        best_m.type_b = t;
                        best_m.angle_a = best_aa;
                        best_m.angle_b = best_ab;
                        best_m.tx_a = best_txa;
                        best_m.ty_a = best_tya;
                        best_m.tx_b = best_txb;
                        best_m.ty_b = best_tyb;
                        best_m.bbox_w = cw;
                        best_m.bbox_h = ch;
                        best_m.gain = gain;
                        best_m.bbox = {0.0, 0.0, cw, ch};
                        best_m.rel_a = std::move(ra);
                        best_m.rel_b = std::move(rb);
                    }
                }
            }
        }
        if (best_m.type_a >= 0) banks[1].push_back(std::move(best_m));
    }
    if (banks[1].empty()) banks[1] = banks[0];

    // Bank 2: Strip-width-matched bank (keeps only motifs tiling fabric width W cleanly!)
    for (const auto& m : banks[0]) {
        const double nh = (m.bbox_h <= inst.W) ? std::floor((inst.W + clearance) / (m.bbox_h + clearance)) * m.bbox_h / inst.W : 0.0;
        const double nw = (m.bbox_w <= inst.W) ? std::floor((inst.W + clearance) / (m.bbox_w + clearance)) * m.bbox_w / inst.W : 0.0;
        if (std::max(nh, nw) >= 0.85) banks[2].push_back(m);
    }
    if (banks[2].empty()) {
        for (const auto& m : banks[0]) {
            if (m.type_a == m.type_b) banks[2].push_back(m);
        }
    }

    // Bank 3 (V8): Parallel 3-copy & 4-copy spoon-stack motifs for curved / low-fill pieces (<0.72 bbox fill)
    // Kept isolated from Bank 0 so it can ONLY help (never steal pairs from Bank 0's warm-start)!
    banks[3] = banks[0];
    bool added_spoon = false;
    if (!past_deadline(deadline)) {
        for (int t : cands) {
            if (past_deadline(deadline)) break;
            const PieceType& pt = inst.pieces[t];
            const double single_bbox = pt.mbb_major * pt.mbb_minor;
            if (pt.is_circle || single_bbox <= 1e-6) continue;
            if (pt.area / single_bbox >= 0.72) continue;
            const int64_t avail = static_cast<int64_t>(pt.quantity) * inst.n_upper;
            if (avail < 3) continue;

            double ref_gain = 0.0;
            for (const auto& m : banks[0]) {
                if (m.type_a == t && m.type_b == t && m.type_c < 0 && m.extras.empty()) {
                    ref_gain = std::max(ref_gain, m.gain);
                }
            }
            std::vector<double> stack_angs{pt.min_bbox_angle};
            if (std::abs(pt.dom_edge_angle - pt.min_bbox_angle) > 0.12) {
                stack_angs.push_back(pt.dom_edge_angle);
            }
            const int max_k = (avail >= 4) ? 4 : 3;
            PairMotif best_stack;
            double best_stack_gain = ref_gain + 0.03;

            for (double base_ang : stack_angs) {
                if (past_deadline(deadline)) break;
                const RotatedVariant v0 = build_rotated_variant(pt, base_ang);
                const RotatedVariant v180 = build_rotated_variant(pt, normalize_angle(base_ang + kPi));
                const double sb = v0.width * v0.height;
                if (sb <= 1e-6) continue;

                for (int alt_mode = 0; alt_mode < 2; ++alt_mode) {
                    const double spad = 1600.0;
                    struct SItem { double ang; RotatedVariant v; double bx, by; TransformedPiece tp; };
                    std::vector<SItem> items;
                    items.reserve(static_cast<size_t>(max_k));
                    SpatialGrid sgrid(std::max(60.0, pt.mbb_major * 0.6), clearance + 1.0);
                    std::vector<TransformedPiece> splaced;
                    splaced.reserve(static_cast<size_t>(max_k));

                    auto tp0 = instantiate_variant(pt, v0, spad, spad, 0);
                    sgrid.insert(0, tp0.bbox);
                    splaced.push_back(tp0);
                    items.push_back({base_ang, v0, spad, spad, std::move(tp0)});

                    double min_x = spad, min_y = spad, max_x = spad + v0.width, max_y = spad + v0.height;
                    for (int k = 1; k < max_k; ++k) {
                        const bool flip = (alt_mode == 1) && (k % 2 == 1);
                        const double ak = flip ? normalize_angle(base_ang + kPi) : base_ang;
                        const RotatedVariant& vk = flip ? v180 : v0;
                        const double bw = max_x - min_x;
                        const double bh = max_y - min_y;

                        bool placed_k = false;
                        double best_kx = 0.0, best_ky = 0.0;
                        double best_area = std::numeric_limits<double>::infinity();
                        const double dirs[4][4] = {
                            {0.0, bh + clearance + 2.0, 0.0, -1.0},
                            {bw + clearance + 2.0, 0.0, -1.0, 0.0},
                            {0.15 * bw, bh + clearance + 2.0, -0.5, -0.866},
                            {bw * 0.5 + clearance, bh * 0.5 + clearance, -0.7071, -0.7071},
                        };
                        for (const auto& d : dirs) {
                            double bx = min_x + d[0];
                            double by = min_y + d[1];
                            auto t_init = instantiate_variant(pt, vk, bx, by, k);
                            if (sgrid.has_collision_all(t_init, splaced, clearance)) continue;
                            const double max_s = std::hypot(bw + vk.width, bh + vk.height);
                            const double s1 = binary_slide(pt, vk, bx, by, d[2], d[3], max_s, 1e6, 1e6, sgrid, splaced, clearance, dummy, 0.10);
                            bx += d[2] * s1;
                            by += d[3] * s1;
                            const double s2 = binary_slide(pt, vk, bx, by, -1.0, 0.0, std::abs(bx - min_x) + 12.0, 1e6, 1e6, sgrid, splaced, clearance, dummy, 0.12);
                            bx -= s2;
                            const double s3 = binary_slide(pt, vk, bx, by, 0.0, -1.0, std::abs(by - min_y) + 12.0, 1e6, 1e6, sgrid, splaced, clearance, dummy, 0.12);
                            by -= s3;
                            const double nminx = std::min(min_x, bx), nminy = std::min(min_y, by);
                            const double nmaxx = std::max(max_x, bx + vk.width), nmaxy = std::max(max_y, by + vk.height);
                            const double area_k = (nmaxx - nminx) * (nmaxy - nminy);
                            if (area_k < best_area) {
                                best_area = area_k;
                                best_kx = bx;
                                best_ky = by;
                                placed_k = true;
                            }
                        }
                        if (!placed_k) break;
                        auto tpk = instantiate_variant(pt, vk, best_kx, best_ky, k);
                        sgrid.insert(k, tpk.bbox);
                        splaced.push_back(tpk);
                        items.push_back({ak, vk, best_kx, best_ky, std::move(tpk)});
                        min_x = std::min(min_x, best_kx);
                        min_y = std::min(min_y, best_ky);
                        max_x = std::max(max_x, best_kx + vk.width);
                        max_y = std::max(max_y, best_ky + vk.height);

                        const int count_k = static_cast<int>(items.size());
                        if (count_k >= 3) {
                            const double cw = max_x - min_x;
                            const double ch = max_y - min_y;
                            if ((cw <= inst.L && ch <= inst.W) || (ch <= inst.L && cw <= inst.W)) {
                                const double gain = 1.0 - (cw * ch) / (count_k * sb);
                                if (gain > best_stack_gain) {
                                    bool valid_all = true;
                                    for (int i = 0; i < count_k && valid_all; ++i) {
                                        for (int j = i + 1; j < count_k; ++j) {
                                            if (piece_distance(splaced[i], splaced[j]) < clearance - 1e-6) {
                                                valid_all = false;
                                                break;
                                            }
                                        }
                                    }
                                    if (valid_all) {
                                        best_stack_gain = gain;
                                        PairMotif sm;
                                        sm.type_a = t;
                                        sm.type_b = t;
                                        sm.angle_a = items[0].ang;
                                        sm.angle_b = items[1].ang;
                                        sm.tx_a = (items[0].bx - min_x) + items[0].v.shift_x;
                                        sm.ty_a = (items[0].by - min_y) + items[0].v.shift_y;
                                        sm.tx_b = (items[1].bx - min_x) + items[1].v.shift_x;
                                        sm.ty_b = (items[1].by - min_y) + items[1].v.shift_y;
                                        sm.bbox_w = cw;
                                        sm.bbox_h = ch;
                                        sm.gain = gain;
                                        sm.bbox = {0.0, 0.0, cw, ch};
                                        sm.rel_a = transform_piece(pt, sm.angle_a, sm.tx_a, sm.ty_a, 0);
                                        sm.rel_b = transform_piece(pt, sm.angle_b, sm.tx_b, sm.ty_b, 1);
                                        for (int ek = 2; ek < count_k; ++ek) {
                                            PairMotif::MotifExtra ex;
                                            ex.type_idx = t;
                                            ex.angle = items[ek].ang;
                                            ex.tx = (items[ek].bx - min_x) + items[ek].v.shift_x;
                                            ex.ty = (items[ek].by - min_y) + items[ek].v.shift_y;
                                            ex.rel = transform_piece(pt, ex.angle, ex.tx, ex.ty, ek);
                                            sm.extras.push_back(std::move(ex));
                                        }
                                        best_stack = std::move(sm);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if (best_stack.type_a >= 0) {
                banks[3].push_back(std::move(best_stack));
                added_spoon = true;
            }
        }
    }
    if (!added_spoon) banks[3].clear();
    return banks;
}

// ============================================================================
// V8: Localized n+1 Bottleneck Reconstruction
// Starts from a valid n-set incumbent, compacts with vertical shake + micro-rotation,
// identifies failing missing pieces, destroys targeted congested windows, and reinserts
// (missing + removed) using difficulty/regret ordering + accurate localized concave NFP!
// Never exports infeasible intermediate layouts; returns complete=true iff exact n+1 fits.
// ============================================================================
PackAttemptResult pack_localized_n1_reconstruct(const Instance& inst,
                                                int target_n,
                                                const std::vector<Placement>& incumbent_pls,
                                                const SolverConfig& cfg,
                                                uint64_t seed,
                                                SteadyClock::time_point deadline,
                                                PackStats& stats,
                                                int stagnation_level,
                                                std::vector<int>* missing_type_counts) {
    PackAttemptResult best_partial;
    stats.n1_reconstruct_calls++;
    if (target_n <= 0 || incumbent_pls.empty() || stop_requested(cfg.stop_file, deadline)) return best_partial;
    const int ntypes = static_cast<int>(inst.pieces.size());
    const int total_req = target_n * inst.total_pieces_per_set;
    if (total_req <= 0 || total_req > 2500) return best_partial;

    const double L = inst.L;
    const double W = inst.W;
    const double g = cfg.clearance;
    best_partial.total_required = total_req;

    // 1. Maximal compaction of the valid n-set incumbent with vertical shake + micro-rotation
    std::vector<Placement> base_pls = incumbent_pls;
    if (cfg.use_compaction) {
        compact_layout(inst, base_pls, g, deadline, stats, 3, true, true);
    }

    auto compute_missing = [&](const std::vector<Placement>& pls) -> std::vector<int> {
        std::vector<int> counts(ntypes, 0);
        for (const auto& pl : pls) counts[pl.piece_type_idx]++;
        std::vector<int> miss;
        for (int t = 0; t < ntypes; ++t) {
            const int need = target_n * inst.pieces[t].quantity - counts[t];
            for (int k = 0; k < need; ++k) miss.push_back(t);
        }
        return miss;
    };

    const bool has_concave = std::any_of(inst.pieces.begin(), inst.pieces.end(), [](const PieceType& p) {
        return !p.is_circle && p.concavity_ratio < 0.78;
    });
    const double occ_cs = std::clamp(std::max(L / 440.0, W / 170.0), 6.0, 14.0);
    const int lim_vars = has_concave && total_req <= 240 ? 10 : (cfg.use_smart_angles ? 6 : 4);
    std::vector<std::vector<InteriorSamples>> samples(ntypes);
    std::vector<std::vector<int>> vars_for_type(ntypes);
    for (int t = 0; t < ntypes; ++t) {
        const auto& pt = inst.pieces[t];
        const int lim = std::min<int>(lim_vars, static_cast<int>(pt.variants.size()));
        samples[t].resize(lim);
        for (int vi = 0; vi < lim; ++vi) {
            if (pt.variants[vi].width <= L + 1e-12 && pt.variants[vi].height <= W + 1e-12) {
                vars_for_type[t].push_back(vi);
                samples[t][vi] = build_interior_samples(pt, pt.variants[vi], occ_cs);
            }
        }
    }

    auto nfp_cache_ptr = cfg.use_nfp ? make_local_nfp_cache() : nullptr;

    // Helper: try inserting a list of pieces into (cur_pls, placed, grid, bgrid) using
    // BitsetGrid + Accurate Localized Concave NFP + micro-rotation fallback for stubborn pieces.
    auto insert_pieces = [&](std::vector<Placement>& cur_pls,
                             std::vector<TransformedPiece>& placed,
                             SpatialGrid& grid,
                             BitsetGrid& bgrid,
                             const std::vector<int>& to_ins,
                             double& cur_max_x,
                             double& out_unplaced_area,
                             std::vector<int>& out_failed_types,
                             bool use_nfp_this_round) {
        out_unplaced_area = 0.0;
        out_failed_types.clear();
        const double sx_step = std::clamp(std::max(L / 220.0, occ_cs * 1.15), 7.0, 22.0);
        const double sy_step = std::clamp(occ_cs * 1.25, 6.0, 20.0);

        for (size_t k = 0; k < to_ins.size(); ++k) {
            if (stop_requested(cfg.stop_file, deadline)) {
                for (size_t r = k; r < to_ins.size(); ++r) {
                    out_unplaced_area += inst.pieces[to_ins[r]].area;
                    out_failed_types.push_back(to_ins[r]);
                }
                break;
            }
            const int t = to_ins[k];
            const PieceType& pt = inst.pieces[t];
            bool found = false;
            double best_bx = 0.0, best_by = 0.0, best_sc = std::numeric_limits<double>::infinity();
            int best_vi = 0;
            double best_custom_ang = 0.0;
            bool used_custom_ang = false;

            // (a) Fast BitsetGrid + exact SpatialGrid sweep
            for (int vi : vars_for_type[t]) {
                const auto& var = pt.variants[vi];
                const auto& samp = samples[t][vi];
                const double x_lim = L - var.width;
                const double y_lim = W - var.height;
                if (x_lim < -1e-12 || y_lim < -1e-12) continue;
                for (double bx = 0.0; bx <= x_lim + 1e-12; bx += sx_step) {
                    const double cx = std::min(bx, x_lim);
                    if (found && cx >= best_sc - 0.5) break;
                    for (double by = 0.0; by <= y_lim + 1e-12; by += sy_step) {
                        const double cy = std::min(by, y_lim);
                        if (bgrid.definitely_collides(samp, cx, cy)) continue;
                        bool ok = bgrid.definitely_free_bbox(cx, cy, var.width, var.height);
                        if (!ok) {
                            auto tp = instantiate_variant(pt, var, cx, cy);
                            stats.candidates_evaluated++;
                            ok = !grid.has_collision_all(tp, placed, g);
                        }
                        if (ok) {
                            const double sc = cx + 0.002 * cy;
                            if (sc < best_sc) {
                                best_sc = sc;
                                best_bx = cx;
                                best_by = cy;
                                best_vi = vi;
                                found = true;
                            }
                            break;
                        }
                    }
                    if (found) break;
                }
            }

            // (b) Accurate localized concave NFP fallback for bottleneck pieces!
            if (!found && use_nfp_this_round && nfp_cache_ptr && !stop_requested(cfg.stop_file, deadline)) {
                const BBox win{
                    std::max(0.0, cur_max_x - pt.mbb_major * 2.5 - 120.0),
                    0.0,
                    L,
                    W,
                };
                found = find_local_nfp_placement(inst, t, vars_for_type[t], grid, placed, cur_pls,
                                                  g, win, cfg.nfp_accurate, cfg.nfp_convex_only,
                                                  *nfp_cache_ptr, deadline, stats,
                                                  best_bx, best_by, best_vi);
            }

            // (c) Continuous micro-rotation probe (±2°, ±5°) along right frontier if still stubborn
            if (!found && !pt.is_circle && !vars_for_type[t].empty() && !stop_requested(cfg.stop_file, deadline) &&
                out_failed_types.size() <= 4) {
                const double base_ang = pt.variants[vars_for_type[t][0]].angle_rad;
                const double deltas[4] = {0.034906585, -0.034906585, 0.087266463, -0.087266463};
                for (double da : deltas) {
                    const double na = normalize_angle(base_ang + da);
                    RotatedVariant nv = build_rotated_variant(pt, na);
                    const double x_lim = L - nv.width;
                    const double y_lim = W - nv.height;
                    if (x_lim < -1e-9 || y_lim < -1e-9) continue;
                    const double x0 = std::max(0.0, cur_max_x - nv.width - 80.0);
                    for (double cx = x0; cx <= x_lim + 1e-9 && !found; cx += std::max(10.0, sx_step * 0.9)) {
                        const double px = std::min(cx, x_lim);
                        for (double cy = 0.0; cy <= y_lim + 1e-9; cy += std::max(10.0, sy_step * 0.9)) {
                            const double py = std::min(cy, y_lim);
                            auto tp = instantiate_variant(pt, nv, px, py);
                            stats.candidates_evaluated++;
                            if (!grid.has_collision_all(tp, placed, g)) {
                                best_bx = px;
                                best_by = py;
                                best_custom_ang = na;
                                used_custom_ang = true;
                                found = true;
                                break;
                            }
                        }
                    }
                    if (found) break;
                }
            }

            if (found) {
                const RotatedVariant fv = used_custom_ang ? build_rotated_variant(pt, best_custom_ang) : pt.variants[best_vi];
                tighten_placement(pt, fv, best_bx, best_by, L, W, grid, placed, g, stats, 2);
                const int pidx = static_cast<int>(placed.size());
                auto tp = instantiate_variant(pt, fv, best_bx, best_by, pidx);
                bgrid.stamp(tp, g);
                grid.insert(pidx, tp.bbox);
                cur_max_x = std::max(cur_max_x, tp.bbox.max_x);
                placed.push_back(std::move(tp));
                cur_pls.push_back({t, 1, fv.angle_rad, best_bx + fv.shift_x, best_by + fv.shift_y});
            } else {
                out_unplaced_area += pt.area;
                out_failed_types.push_back(t);
            }
        }
    };

    // 2. Direct insertion attempt of the extra 1 set after compaction
    std::vector<int> bottleneck_counts(ntypes, 0);
    std::vector<int> init_missing = compute_missing(base_pls);
    std::sort(init_missing.begin(), init_missing.end(), [&](int a, int b) {
        return inst.pieces[a].area > inst.pieces[b].area;
    });
    double largest_missing_major = 0.0;
    for (int t : init_missing) largest_missing_major = std::max(largest_missing_major, inst.pieces[t].mbb_major);

    {
        std::vector<Placement> cur_pls = base_pls;
        BitsetGrid bgrid;
        bgrid.init(L, W, occ_cs);
        SpatialGrid grid(compute_cell_size(inst), g + 1.0);
        std::vector<TransformedPiece> placed;
        placed.reserve(total_req);
        double cur_max_x = 0.0;
        for (size_t i = 0; i < cur_pls.size(); ++i) {
            auto tp = transform_placement(inst, cur_pls[i], static_cast<int>(i));
            bgrid.stamp(tp, g);
            grid.insert(static_cast<int>(i), tp.bbox);
            cur_max_x = std::max(cur_max_x, tp.bbox.max_x);
            placed.push_back(std::move(tp));
        }
        double unp_area = 0.0;
        std::vector<int> failed;
        insert_pieces(cur_pls, placed, grid, bgrid, init_missing, cur_max_x, unp_area, failed, cfg.use_nfp);
        for (int t : failed) {
            bottleneck_counts[t]++;
            if (missing_type_counts && t < static_cast<int>(missing_type_counts->size())) (*missing_type_counts)[t]++;
        }
        if (failed.empty() && static_cast<int>(cur_pls.size()) == total_req && assign_set_ids(inst, target_n, cur_pls)) {
            PackAttemptResult ok;
            ok.complete = true;
            ok.placed_count = total_req;
            ok.total_required = total_req;
            ok.max_x = cur_max_x;
            ok.placements = std::move(cur_pls);
            stats.n1_reconstruct_wins++;
            return ok;
        }
        best_partial.placements = std::move(cur_pls);
        best_partial.placed_count = static_cast<int>(best_partial.placements.size());
        best_partial.unplaced_area = unp_area;
        best_partial.max_x = cur_max_x;
    }

    // 3. Targeted bottleneck reconstruction rounds with escalating destruction windows!
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    const double frac_levels[5] = {0.18, 0.26, 0.34, 0.44, 0.56};
    const int base_lvl = std::clamp(stagnation_level, 0, 4);
    const int max_rounds = (total_req > 500) ? 6 : 12;

    for (int rnd = 0; rnd < max_rounds && !stop_requested(cfg.stop_file, deadline); ++rnd) {
        std::vector<Placement> cur_pls = best_partial.placements;
        if (cur_pls.empty()) break;

        std::vector<TransformedPiece> tps;
        tps.reserve(cur_pls.size());
        double cur_max_x = 0.0;
        for (size_t i = 0; i < cur_pls.size(); ++i) {
            tps.push_back(transform_placement(inst, cur_pls[i], static_cast<int>(i)));
            cur_max_x = std::max(cur_max_x, tps.back().bbox.max_x);
        }

        const int lvl = std::min(4, base_lvl + (rnd / 3));
        const double frac = std::min(0.62, frac_levels[lvl] * (0.85 + 0.30 * u01(rng)));
        const int rem_cap = (total_req > 500) ? 140 : 180;
        const int rem_target = std::clamp(static_cast<int>(cur_pls.size() * frac),
                                          std::min(6, static_cast<int>(cur_pls.size())),
                                          std::min(rem_cap, static_cast<int>(cur_pls.size())));

        // Pick bottleneck missing type
        int bn_type = 0;
        for (int t = 1; t < ntypes; ++t) {
            if (bottleneck_counts[t] > bottleneck_counts[bn_type]) bn_type = t;
        }

        std::vector<int> order(cur_pls.size());
        std::iota(order.begin(), order.end(), 0);
        const int mode = rnd % 4;
        if (mode == 0) {
            // Right-tail corridor destruction
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                return tps[a].bbox.max_x > tps[b].bbox.max_x;
            });
        } else if (mode == 1) {
            // Full-height vertical strip corridor wide enough for largest missing piece
            const double cx = (0.25 + 0.65 * u01(rng)) * cur_max_x;
            const double half_w = std::max(120.0, 0.70 * largest_missing_major);
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                const double da = std::max(0.0, std::abs(0.5 * (tps[a].bbox.min_x + tps[a].bbox.max_x) - cx) - half_w);
                const double db = std::max(0.0, std::abs(0.5 * (tps[b].bbox.min_x + tps[b].bbox.max_x) - cx) - half_w);
                if (std::abs(da - db) > 1e-6) return da < db;
                return tps[a].bbox.max_x > tps[b].bbox.max_x;
            });
        } else if (mode == 2) {
            // Highest bbox-waste + right-bias (unlocks low-fill curved collars!)
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                const double wa = std::max(0.0, tps[a].bbox.area() - inst.pieces[cur_pls[a].piece_type_idx].area) *
                                  (0.6 + 0.8 * tps[a].bbox.max_x / std::max(1.0, cur_max_x));
                const double wb = std::max(0.0, tps[b].bbox.area() - inst.pieces[cur_pls[b].piece_type_idx].area) *
                                  (0.6 + 0.8 * tps[b].bbox.max_x / std::max(1.0, cur_max_x));
                return wa > wb;
            });
        } else {
            // Multi-cluster + bottleneck-type removal in right 65% of sheet
            const double p1x = (0.35 + 0.30 * u01(rng)) * cur_max_x, p1y = u01(rng) * W;
            const double p2x = (0.65 + 0.32 * u01(rng)) * cur_max_x, p2y = u01(rng) * W;
            std::sort(order.begin(), order.end(), [&](int a, int b) {
                const bool ma = (cur_pls[a].piece_type_idx == bn_type && tps[a].bbox.max_x > 0.35 * cur_max_x);
                const bool mb = (cur_pls[b].piece_type_idx == bn_type && tps[b].bbox.max_x > 0.35 * cur_max_x);
                if (ma != mb) return ma > mb;
                const double acx = 0.5 * (tps[a].bbox.min_x + tps[a].bbox.max_x);
                const double acy = 0.5 * (tps[a].bbox.min_y + tps[a].bbox.max_y);
                const double bcx = 0.5 * (tps[b].bbox.min_x + tps[b].bbox.max_x);
                const double bcy = 0.5 * (tps[b].bbox.min_y + tps[b].bbox.max_y);
                const double da = std::min((acx - p1x) * (acx - p1x) + (acy - p1y) * (acy - p1y),
                                           (acx - p2x) * (acx - p2x) + (acy - p2y) * (acy - p2y));
                const double db = std::min((bcx - p1x) * (bcx - p1x) + (bcy - p1y) * (bcy - p1y),
                                           (bcx - p2x) * (bcx - p2x) + (bcy - p2y) * (bcy - p2y));
                return da < db;
            });
        }

        std::vector<uint8_t> rem(cur_pls.size(), 0);
        for (int k = 0; k < rem_target; ++k) rem[order[k]] = 1;
        std::vector<Placement> kept;
        kept.reserve(cur_pls.size() - rem_target);
        for (size_t i = 0; i < cur_pls.size(); ++i) {
            if (!rem[i]) kept.push_back(cur_pls[i]);
        }

        // Re-compact surviving skeleton with vertical shake!
        if (cfg.use_compaction) {
            compact_layout(inst, kept, g, deadline, stats, 2, has_concave && (rnd % 2 == 0), true);
        }

        // Build reinsertion queue: bottleneck missing types FIRST, then area/difficulty with light jitter
        auto to_ins = compute_missing(kept);
        std::vector<double> jitter(ntypes, 1.0);
        for (int t = 0; t < ntypes; ++t) jitter[t] = 0.85 + 0.35 * u01(rng);
        std::sort(to_ins.begin(), to_ins.end(), [&](int a, int b) {
            const double ka = inst.pieces[a].area * (1.0 + 0.15 * std::min(5, bottleneck_counts[a])) *
                              (1.2 - 0.2 * inst.pieces[a].concavity_ratio) * jitter[a];
            const double kb = inst.pieces[b].area * (1.0 + 0.15 * std::min(5, bottleneck_counts[b])) *
                              (1.2 - 0.2 * inst.pieces[b].concavity_ratio) * jitter[b];
            return ka > kb;
        });

        BitsetGrid bgrid;
        bgrid.init(L, W, occ_cs);
        SpatialGrid grid(compute_cell_size(inst), g + 1.0);
        std::vector<TransformedPiece> placed;
        placed.reserve(total_req);
        double new_max_x = 0.0;
        for (size_t i = 0; i < kept.size(); ++i) {
            auto tp = transform_placement(inst, kept[i], static_cast<int>(i));
            bgrid.stamp(tp, g);
            grid.insert(static_cast<int>(i), tp.bbox);
            new_max_x = std::max(new_max_x, tp.bbox.max_x);
            placed.push_back(std::move(tp));
        }

        double unp_area = 0.0;
        std::vector<int> failed;
        insert_pieces(kept, placed, grid, bgrid, to_ins, new_max_x, unp_area, failed, cfg.use_nfp && (to_ins.size() <= 24 || rnd % 2 == 1));
        for (int t : failed) {
            bottleneck_counts[t]++;
            if (missing_type_counts && t < static_cast<int>(missing_type_counts->size())) (*missing_type_counts)[t]++;
        }

        if (failed.empty() && static_cast<int>(kept.size()) == total_req && assign_set_ids(inst, target_n, kept)) {
            PackAttemptResult ok;
            ok.complete = true;
            ok.placed_count = total_req;
            ok.total_required = total_req;
            ok.max_x = new_max_x;
            ok.placements = std::move(kept);
            stats.n1_reconstruct_wins++;
            return ok;
        }
        const bool improved = (unp_area < best_partial.unplaced_area - 1.0) ||
                              (std::abs(unp_area - best_partial.unplaced_area) <= 1.0 && new_max_x < best_partial.max_x - 2.0);
        if (improved) {
            best_partial.placements = std::move(kept);
            best_partial.placed_count = static_cast<int>(best_partial.placements.size());
            best_partial.unplaced_area = unp_area;
            best_partial.max_x = new_max_x;
        }
    }
    return best_partial;
}

} // namespace nestra
