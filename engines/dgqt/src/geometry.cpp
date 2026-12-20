#include "nestra/geometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace nestra {

double cross2(const Point& a, const Point& b) {
    return a.x * b.y - a.y * b.x;
}

double cross3(const Point& o, const Point& a, const Point& b) {
    return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

double dot2(const Point& a, const Point& b) {
    return a.x * b.x + a.y * b.y;
}

double dist_sq(const Point& a, const Point& b) {
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    return dx * dx + dy * dy;
}

double dist(const Point& a, const Point& b) {
    return std::sqrt(dist_sq(a, b));
}

double normalize_angle(double rad) {
    double a = std::fmod(rad, kTwoPi);
    if (a < 0.0) a += kTwoPi;
    if (a >= kTwoPi) a = 0.0;
    return a;
}

double signed_area(const std::vector<Point>& verts) {
    const size_t n = verts.size();
    if (n < 3) return 0.0;
    double s = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const Point& p1 = verts[i];
        const Point& p2 = verts[(i + 1) % n];
        s += p1.x * p2.y - p2.x * p1.y;
    }
    return 0.5 * s;
}

double polygon_area(const std::vector<Point>& verts) {
    return std::abs(signed_area(verts));
}

double polygon_perimeter(const std::vector<Point>& verts) {
    const size_t n = verts.size();
    if (n < 2) return 0.0;
    double p = 0.0;
    for (size_t i = 0; i < n; ++i) {
        p += dist(verts[i], verts[(i + 1) % n]);
    }
    return p;
}

Point polygon_centroid(const std::vector<Point>& verts) {
    const size_t n = verts.size();
    if (n == 0) return {0.0, 0.0};
    double a2 = 0.0;
    double cx = 0.0;
    double cy = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const Point& p1 = verts[i];
        const Point& p2 = verts[(i + 1) % n];
        const double c = p1.x * p2.y - p2.x * p1.y;
        a2 += c;
        cx += (p1.x + p2.x) * c;
        cy += (p1.y + p2.y) * c;
    }
    if (std::abs(a2) < 1e-12) {
        return compute_vertex_mean(verts);
    }
    return {cx / (3.0 * a2), cy / (3.0 * a2)};
}

Point compute_vertex_mean(const std::vector<Point>& verts) {
    if (verts.empty()) return {0.0, 0.0};
    double sx = 0.0, sy = 0.0;
    for (const auto& p : verts) {
        sx += p.x;
        sy += p.y;
    }
    const double inv = 1.0 / static_cast<double>(verts.size());
    return {sx * inv, sy * inv};
}

BBox compute_bbox(const std::vector<Point>& verts) {
    if (verts.empty()) return {};
    BBox b{verts[0].x, verts[0].y, verts[0].x, verts[0].y};
    for (size_t i = 1; i < verts.size(); ++i) {
        if (verts[i].x < b.min_x) b.min_x = verts[i].x;
        if (verts[i].y < b.min_y) b.min_y = verts[i].y;
        if (verts[i].x > b.max_x) b.max_x = verts[i].x;
        if (verts[i].y > b.max_y) b.max_y = verts[i].y;
    }
    return b;
}

std::vector<Point> compute_convex_hull(std::vector<Point> pts) {
    if (pts.size() <= 1) return pts;
    std::sort(pts.begin(), pts.end(), [](const Point& a, const Point& b) {
        if (a.x != b.x) return a.x < b.x;
        return a.y < b.y;
    });
    pts.erase(std::unique(pts.begin(), pts.end(), [](const Point& a, const Point& b) {
                  return std::abs(a.x - b.x) < 1e-12 && std::abs(a.y - b.y) < 1e-12;
              }),
              pts.end());
    if (pts.size() <= 2) return pts;

    std::vector<Point> lower, upper;
    lower.reserve(pts.size());
    upper.reserve(pts.size());
    for (const auto& p : pts) {
        while (lower.size() >= 2 && cross3(lower[lower.size() - 2], lower.back(), p) <= 0.0) {
            lower.pop_back();
        }
        lower.push_back(p);
    }
    for (auto it = pts.rbegin(); it != pts.rend(); ++it) {
        while (upper.size() >= 2 && cross3(upper[upper.size() - 2], upper.back(), *it) <= 0.0) {
            upper.pop_back();
        }
        upper.push_back(*it);
    }
    lower.pop_back();
    upper.pop_back();
    lower.insert(lower.end(), upper.begin(), upper.end());
    return lower;
}

void compute_min_area_bbox(const std::vector<Point>& hull,
                           double& out_angle,
                           double& out_major,
                           double& out_minor) {
    out_angle = 0.0;
    out_major = 0.0;
    out_minor = 0.0;
    const size_t n = hull.size();
    if (n < 3) return;

    double best_area = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < n; ++i) {
        const Point& p1 = hull[i];
        const Point& p2 = hull[(i + 1) % n];
        const double dx = p2.x - p1.x;
        const double dy = p2.y - p1.y;
        const double len = std::hypot(dx, dy);
        if (len < 1e-12) continue;

        const double ang = -std::atan2(dy, dx);
        const double c = std::cos(ang);
        const double s = std::sin(ang);

        double min_x = std::numeric_limits<double>::infinity();
        double min_y = std::numeric_limits<double>::infinity();
        double max_x = -std::numeric_limits<double>::infinity();
        double max_y = -std::numeric_limits<double>::infinity();

        for (const auto& p : hull) {
            const double rx = p.x * c - p.y * s;
            const double ry = p.x * s + p.y * c;
            if (rx < min_x) min_x = rx;
            if (rx > max_x) max_x = rx;
            if (ry < min_y) min_y = ry;
            if (ry > max_y) max_y = ry;
        }
        const double w = max_x - min_x;
        const double h = max_y - min_y;
        const double area = w * h;
        if (area < best_area) {
            best_area = area;
            // Ensure major edge is horizontal (along X fabric length L)
            if (w >= h) {
                out_angle = normalize_angle(ang);
                out_major = w;
                out_minor = h;
            } else {
                out_angle = normalize_angle(ang + 0.5 * kPi);
                out_major = h;
                out_minor = w;
            }
        }
    }
}

bool check_rotational_symmetry(const std::vector<Point>& verts, double angle_rad, double tol) {
    const size_t n = verts.size();
    if (n < 3) return false;
    const Point center = compute_vertex_mean(verts);
    const double c = std::cos(angle_rad);
    const double s = std::sin(angle_rad);
    const double tol_sq = tol * tol;

    std::vector<Point> orig(n), rot(n);
    for (size_t i = 0; i < n; ++i) {
        const double dx = verts[i].x - center.x;
        const double dy = verts[i].y - center.y;
        orig[i] = {dx, dy};
        rot[i] = {dx * c - dy * s, dx * s + dy * c};
    }

    for (const auto& r : rot) {
        bool matched = false;
        for (const auto& o : orig) {
            if (dist_sq(r, o) <= tol_sq) {
                matched = true;
                break;
            }
        }
        if (!matched) return false;
    }
    return true;
}

static void add_unique_angle(std::vector<double>& list, double ang, double min_diff_rad = 0.035) {
    ang = normalize_angle(ang);
    for (double existing : list) {
        double d = std::abs(existing - ang);
        if (d > kPi) d = kTwoPi - d;
        if (d < min_diff_rad) return;
    }
    list.push_back(ang);
}

RotatedVariant build_rotated_variant(const PieceType& pt, double angle_rad) {
    RotatedVariant var;
    var.angle_rad = normalize_angle(angle_rad);

    if (pt.is_circle) {
        var.width = 2.0 * pt.radius;
        var.height = 2.0 * pt.radius;
        var.shift_x = pt.radius;
        var.shift_y = pt.radius;
        var.local_centroid = {pt.radius, pt.radius};
        return var;
    }

    const double c = std::cos(var.angle_rad);
    const double s = std::sin(var.angle_rad);
    const size_t n = pt.vertices.size();
    var.verts.resize(n);

    double min_x = std::numeric_limits<double>::infinity();
    double min_y = std::numeric_limits<double>::infinity();
    double max_x = -std::numeric_limits<double>::infinity();
    double max_y = -std::numeric_limits<double>::infinity();

    for (size_t i = 0; i < n; ++i) {
        const double rx = pt.vertices[i].x * c - pt.vertices[i].y * s;
        const double ry = pt.vertices[i].x * s + pt.vertices[i].y * c;
        var.verts[i] = {rx, ry};
        if (rx < min_x) min_x = rx;
        if (rx > max_x) max_x = rx;
        if (ry < min_y) min_y = ry;
        if (ry > max_y) max_y = ry;
    }

    var.shift_x = -min_x;
    var.shift_y = -min_y;
    var.width = max_x - min_x;
    var.height = max_y - min_y;

    for (auto& v : var.verts) {
        v.x += var.shift_x;
        v.y += var.shift_y;
    }

    var.edge_boxes.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const Point& a = var.verts[i];
        const Point& b = var.verts[(i + 1) % n];
        var.edge_boxes[i] = {
            std::min(a.x, b.x),
            std::min(a.y, b.y),
            std::max(a.x, b.x),
            std::max(a.y, b.y),
        };
    }

    var.local_centroid = {
        pt.centroid.x * c - pt.centroid.y * s + var.shift_x,
        pt.centroid.x * s + pt.centroid.y * c + var.shift_y,
    };
    return var;
}

void analyze_piece_type(PieceType& pt, int max_angle_variants) {
    pt.base_angles.clear();
    pt.smart_angles.clear();
    pt.variants.clear();

    if (pt.is_circle) {
        pt.area = kPi * pt.radius * pt.radius;
        pt.hull_area = pt.area;
        pt.concavity_ratio = 1.0;
        pt.centroid = {0.0, 0.0};
        pt.vertex_mean = {0.0, 0.0};
        pt.circumradius = pt.radius;
        pt.perimeter = kTwoPi * pt.radius;
        pt.orig_bbox = {-pt.radius, -pt.radius, pt.radius, pt.radius};
        pt.mbb_major = 2.0 * pt.radius;
        pt.mbb_minor = 2.0 * pt.radius;
        pt.aspect_ratio = 1.0;
        pt.rot_sym_180 = true;
        pt.rot_sym_90 = true;
        pt.base_angles.push_back(0.0);
        pt.smart_angles.push_back(0.0);
        pt.variants.push_back(build_rotated_variant(pt, 0.0));
        return;
    }

    pt.area = polygon_area(pt.vertices);
    pt.perimeter = polygon_perimeter(pt.vertices);
    pt.centroid = polygon_centroid(pt.vertices);
    pt.vertex_mean = compute_vertex_mean(pt.vertices);
    pt.orig_bbox = compute_bbox(pt.vertices);

    pt.circumradius = 0.0;
    for (const auto& v : pt.vertices) {
        pt.circumradius = std::max(pt.circumradius, dist(v, pt.centroid));
    }

    pt.hull = compute_convex_hull(pt.vertices);
    pt.hull_area = polygon_area(pt.hull);
    pt.concavity_ratio = (pt.hull_area > 1e-12) ? std::min(1.0, pt.area / pt.hull_area) : 1.0;

    compute_min_area_bbox(pt.hull, pt.min_bbox_angle, pt.mbb_major, pt.mbb_minor);
    pt.aspect_ratio = (pt.mbb_minor > 1e-6) ? (pt.mbb_major / pt.mbb_minor) : 1.0;

    // Longest edge dominant angle
    double max_edge_len = -1.0;
    double best_edge_ang = 0.0;
    std::vector<std::pair<double, double>> edge_dirs; // (len, angle_to_align_horiz)
    const size_t n = pt.vertices.size();
    edge_dirs.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const Point& a = pt.vertices[i];
        const Point& b = pt.vertices[(i + 1) % n];
        const double dx = b.x - a.x;
        const double dy = b.y - a.y;
        const double len = std::hypot(dx, dy);
        if (len < 1e-6) continue;
        const double align_ang = normalize_angle(-std::atan2(dy, dx));
        edge_dirs.push_back({len, align_ang});
        if (len > max_edge_len) {
            max_edge_len = len;
            best_edge_ang = align_ang;
        }
    }
    pt.dom_edge_angle = best_edge_ang;
    std::sort(edge_dirs.begin(), edge_dirs.end(), [](const auto& a, const auto& b) {
        return a.first > b.first;
    });

    pt.rot_sym_180 = check_rotational_symmetry(pt.vertices, kPi, 0.05);
    pt.rot_sym_90 = pt.rot_sym_180 && check_rotational_symmetry(pt.vertices, 0.5 * kPi, 0.05);

    // Base angles: min-area bbox orientation + orthogonal rotations
    add_unique_angle(pt.base_angles, pt.min_bbox_angle);
    if (!pt.rot_sym_180) {
        add_unique_angle(pt.base_angles, pt.min_bbox_angle + kPi);
    }
    if (!pt.rot_sym_90) {
        add_unique_angle(pt.base_angles, pt.min_bbox_angle + 0.5 * kPi);
        if (!pt.rot_sym_180) {
            add_unique_angle(pt.base_angles, pt.min_bbox_angle + 1.5 * kPi);
        }
    }
    add_unique_angle(pt.base_angles, 0.0);
    if (!pt.rot_sym_90) add_unique_angle(pt.base_angles, 0.5 * kPi);
    if (!pt.rot_sym_180) add_unique_angle(pt.base_angles, kPi);
    if (!pt.rot_sym_90 && !pt.rot_sym_180) add_unique_angle(pt.base_angles, 1.5 * kPi);

    // Smart adaptive angles: start with min-area bbox + 0/90/180/270 + top dominant edges + coarse grid
    const double period = pt.rot_sym_90 ? (0.5 * kPi) : (pt.rot_sym_180 ? kPi : kTwoPi);
    // Strongly concave shapes (stars, gears, L/T/U) benefit from finer orientation sampling
    const int eff_max_vars = (pt.concavity_ratio < 0.78) ? std::max(max_angle_variants, 16) : max_angle_variants;
    auto add_sym = [&](double ang, double min_diff = 0.05) {
        if (static_cast<int>(pt.smart_angles.size()) >= eff_max_vars) return;
        double a = std::fmod(normalize_angle(ang), period);
        add_unique_angle(pt.smart_angles, a, min_diff);
    };

    add_sym(pt.min_bbox_angle);
    add_sym(pt.min_bbox_angle + kPi);
    add_sym(pt.min_bbox_angle + 0.5 * kPi);
    add_sym(pt.min_bbox_angle + 1.5 * kPi);
    add_sym(0.0);
    add_sym(kPi);
    add_sym(0.5 * kPi);
    add_sym(1.5 * kPi);

    for (size_t i = 0; i < edge_dirs.size() && static_cast<int>(pt.smart_angles.size()) < eff_max_vars; ++i) {
        add_sym(edge_dirs[i].second, 0.08);
        add_sym(edge_dirs[i].second + kPi, 0.08);
    }

    // Fill remaining slots with uniform angular grid
    const int grid_steps = (pt.concavity_ratio < 0.78) ? 24 : 12;
    for (int i = 0; i < grid_steps && static_cast<int>(pt.smart_angles.size()) < eff_max_vars; ++i) {
        add_sym(period * static_cast<double>(i) / static_cast<double>(grid_steps), 0.08);
    }

    pt.variants.reserve(pt.smart_angles.size());
    for (double ang : pt.smart_angles) {
        pt.variants.push_back(build_rotated_variant(pt, ang));
    }
}

TransformedPiece transform_piece(const PieceType& pt,
                                 double angle_rad,
                                 double tx,
                                 double ty,
                                 int placement_idx) {
    TransformedPiece tp;
    tp.piece_type_idx = pt.index;
    tp.placement_idx = placement_idx;
    tp.is_circle = pt.is_circle;
    tp.radius = pt.radius;

    if (pt.is_circle) {
        tp.center = {tx, ty};
        tp.bbox = {tx - pt.radius, ty - pt.radius, tx + pt.radius, ty + pt.radius};
        return tp;
    }

    const double c = std::cos(angle_rad);
    const double s = std::sin(angle_rad);
    const size_t n = pt.vertices.size();
    tp.verts.resize(n);

    double min_x = std::numeric_limits<double>::infinity();
    double min_y = std::numeric_limits<double>::infinity();
    double max_x = -std::numeric_limits<double>::infinity();
    double max_y = -std::numeric_limits<double>::infinity();

    for (size_t i = 0; i < n; ++i) {
        const double wx = pt.vertices[i].x * c - pt.vertices[i].y * s + tx;
        const double wy = pt.vertices[i].x * s + pt.vertices[i].y * c + ty;
        tp.verts[i] = {wx, wy};
        if (wx < min_x) min_x = wx;
        if (wx > max_x) max_x = wx;
        if (wy < min_y) min_y = wy;
        if (wy > max_y) max_y = wy;
    }
    tp.bbox = {min_x, min_y, max_x, max_y};
    tp.edge_boxes.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const Point& a = tp.verts[i];
        const Point& b = tp.verts[(i + 1) % n];
        tp.edge_boxes[i] = {
            std::min(a.x, b.x),
            std::min(a.y, b.y),
            std::max(a.x, b.x),
            std::max(a.y, b.y),
        };
    }
    return tp;
}

TransformedPiece transform_placement(const Instance& inst,
                                     const Placement& pl,
                                     int placement_idx) {
    return transform_piece(inst.pieces[pl.piece_type_idx], pl.angle_rad, pl.tx, pl.ty, placement_idx);
}

TransformedPiece instantiate_variant(const PieceType& pt,
                                     const RotatedVariant& var,
                                     double bx,
                                     double by,
                                     int placement_idx) {
    TransformedPiece tp;
    tp.piece_type_idx = pt.index;
    tp.placement_idx = placement_idx;
    tp.is_circle = pt.is_circle;
    tp.radius = pt.radius;

    if (pt.is_circle) {
        tp.center = {bx + pt.radius, by + pt.radius};
        tp.bbox = {bx, by, bx + 2.0 * pt.radius, by + 2.0 * pt.radius};
        return tp;
    }

    const size_t n = var.verts.size();
    tp.verts.resize(n);
    tp.edge_boxes.resize(n);
    for (size_t i = 0; i < n; ++i) {
        tp.verts[i] = {var.verts[i].x + bx, var.verts[i].y + by};
        const BBox& eb = var.edge_boxes[i];
        tp.edge_boxes[i] = {eb.min_x + bx, eb.min_y + by, eb.max_x + bx, eb.max_y + by};
    }
    tp.bbox = {bx, by, bx + var.width, by + var.height};
    return tp;
}

double point_to_segment_dist_sq(const Point& p, const Point& a, const Point& b) {
    const double abx = b.x - a.x;
    const double aby = b.y - a.y;
    const double apx = p.x - a.x;
    const double apy = p.y - a.y;
    const double ab_len_sq = abx * abx + aby * aby;
    if (ab_len_sq <= 1e-24) {
        return apx * apx + apy * apy;
    }
    double t = (apx * abx + apy * aby) / ab_len_sq;
    if (t < 0.0) t = 0.0;
    else if (t > 1.0) t = 1.0;
    const double dx = p.x - (a.x + t * abx);
    const double dy = p.y - (a.y + t * aby);
    return dx * dx + dy * dy;
}

static bool on_segment(const Point& a, const Point& b, const Point& p, double eps) {
    return p.x >= std::min(a.x, b.x) - eps && p.x <= std::max(a.x, b.x) + eps &&
           p.y >= std::min(a.y, b.y) - eps && p.y <= std::max(a.y, b.y) + eps;
}

bool segments_intersect(const Point& a, const Point& b, const Point& c, const Point& d, double eps) {
    const double min_ax = std::min(a.x, b.x), max_ax = std::max(a.x, b.x);
    const double min_cx = std::min(c.x, d.x), max_cx = std::max(c.x, d.x);
    if (max_ax + eps < min_cx || max_cx + eps < min_ax) return false;

    const double min_ay = std::min(a.y, b.y), max_ay = std::max(a.y, b.y);
    const double min_cy = std::min(c.y, d.y), max_cy = std::max(c.y, d.y);
    if (max_ay + eps < min_cy || max_cy + eps < min_ay) return false;

    const double s1 = cross3(a, b, c);
    const double s2 = cross3(a, b, d);
    const double s3 = cross3(c, d, a);
    const double s4 = cross3(c, d, b);

    const double len_ab = std::hypot(b.x - a.x, b.y - a.y);
    const double len_cd = std::hypot(d.x - c.x, d.y - c.y);
    const double tol_ab = eps * std::max(1.0, len_ab);
    const double tol_cd = eps * std::max(1.0, len_cd);

    const int o1 = (s1 > tol_ab) ? 1 : ((s1 < -tol_ab) ? -1 : 0);
    const int o2 = (s2 > tol_ab) ? 1 : ((s2 < -tol_ab) ? -1 : 0);
    const int o3 = (s3 > tol_cd) ? 1 : ((s3 < -tol_cd) ? -1 : 0);
    const int o4 = (s4 > tol_cd) ? 1 : ((s4 < -tol_cd) ? -1 : 0);

    if (o1 != o2 && o3 != o4) return true;
    if (o1 == 0 && on_segment(a, b, c, eps)) return true;
    if (o2 == 0 && on_segment(a, b, d, eps)) return true;
    if (o3 == 0 && on_segment(c, d, a, eps)) return true;
    if (o4 == 0 && on_segment(c, d, b, eps)) return true;
    return false;
}

double segment_to_segment_dist_sq(const Point& a, const Point& b, const Point& c, const Point& d) {
    if (segments_intersect(a, b, c, d, 1e-12)) return 0.0;
    double best = point_to_segment_dist_sq(a, c, d);
    best = std::min(best, point_to_segment_dist_sq(b, c, d));
    best = std::min(best, point_to_segment_dist_sq(c, a, b));
    best = std::min(best, point_to_segment_dist_sq(d, a, b));
    return best;
}

bool point_in_polygon(const Point& p, const std::vector<Point>& poly, double eps) {
    const size_t n = poly.size();
    if (n < 3) return false;
    bool inside = false;
    const double eps_sq = eps * eps;
    for (size_t i = 0, j = n - 1; i < n; j = i++) {
        const Point& a = poly[j];
        const Point& b = poly[i];
        if (point_to_segment_dist_sq(p, a, b) <= eps_sq) {
            return true;
        }
        const bool cond = ((b.y > p.y) != (a.y > p.y));
        if (cond) {
            const double x_int = a.x + (p.y - a.y) * (b.x - a.x) / (b.y - a.y);
            if (p.x < x_int) inside = !inside;
        }
    }
    return inside;
}

double point_to_polygon_dist(const Point& p, const std::vector<Point>& poly) {
    if (point_in_polygon(p, poly, 1e-12)) return 0.0;
    double best_sq = std::numeric_limits<double>::infinity();
    const size_t n = poly.size();
    for (size_t i = 0; i < n; ++i) {
        const double dsq = point_to_segment_dist_sq(p, poly[i], poly[(i + 1) % n]);
        if (dsq < best_sq) best_sq = dsq;
    }
    return std::sqrt(best_sq);
}

bool circle_polygon_violates(const Point& center,
                             double radius,
                             const TransformedPiece& poly,
                             double min_gap) {
    const double req = radius + min_gap;
    // Broad phase bbox check
    if (center.x + req < poly.bbox.min_x || center.x - req > poly.bbox.max_x ||
        center.y + req < poly.bbox.min_y || center.y - req > poly.bbox.max_y) {
        return false;
    }
    const double req_sq = req * req;
    const size_t n = poly.verts.size();
    for (size_t i = 0; i < n; ++i) {
        const BBox& eb = poly.edge_boxes[i];
        if (center.x + req < eb.min_x || center.x - req > eb.max_x ||
            center.y + req < eb.min_y || center.y - req > eb.max_y) {
            continue;
        }
        if (point_to_segment_dist_sq(center, poly.verts[i], poly.verts[(i + 1) % n]) < req_sq) {
            return true;
        }
    }
    return point_in_polygon(center, poly.verts, 1e-12);
}

static double bbox_gap_sq(const BBox& a, const BBox& b) {
    double dx = 0.0;
    if (a.max_x < b.min_x) dx = b.min_x - a.max_x;
    else if (b.max_x < a.min_x) dx = a.min_x - b.max_x;
    double dy = 0.0;
    if (a.max_y < b.min_y) dy = b.min_y - a.max_y;
    else if (b.max_y < a.min_y) dy = a.min_y - b.max_y;
    return dx * dx + dy * dy;
}

double piece_distance(const TransformedPiece& a, const TransformedPiece& b) {
    if (a.is_circle && b.is_circle) {
        return std::max(0.0, dist(a.center, b.center) - a.radius - b.radius);
    }
    if (a.is_circle && !b.is_circle) {
        return std::max(0.0, point_to_polygon_dist(a.center, b.verts) - a.radius);
    }
    if (!a.is_circle && b.is_circle) {
        return std::max(0.0, point_to_polygon_dist(b.center, a.verts) - b.radius);
    }

    // Polygon-polygon exact minimum Euclidean distance (concave-aware)
    const size_t na = a.verts.size();
    const size_t nb = b.verts.size();
    if (na < 3 || nb < 3) return std::numeric_limits<double>::infinity();

    // Check full containment only if bboxes overlap
    if (a.bbox.intersects_expanded(b.bbox, 1e-12)) {
        if (point_in_polygon(a.verts[0], b.verts, 1e-12)) return 0.0;
        if (point_in_polygon(b.verts[0], a.verts, 1e-12)) return 0.0;
    }

    double best_sq = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < na; ++i) {
        const BBox& ea = a.edge_boxes[i];
        const Point& a1 = a.verts[i];
        const Point& a2 = a.verts[(i + 1) % na];
        for (size_t j = 0; j < nb; ++j) {
            const BBox& eb = b.edge_boxes[j];
            if (bbox_gap_sq(ea, eb) >= best_sq) continue;
            const double dsq = segment_to_segment_dist_sq(a1, a2, b.verts[j], b.verts[(j + 1) % nb]);
            if (dsq < best_sq) {
                best_sq = dsq;
                if (best_sq == 0.0) return 0.0;
            }
        }
    }
    return std::sqrt(best_sq);
}

bool pieces_violate_clearance(const TransformedPiece& a,
                              const TransformedPiece& b,
                              double min_gap) {
    if (!a.bbox.intersects_expanded(b.bbox, min_gap)) return false;

    if (a.is_circle && b.is_circle) {
        const double req = a.radius + b.radius + min_gap;
        return dist_sq(a.center, b.center) < req * req;
    }
    if (a.is_circle && !b.is_circle) {
        return circle_polygon_violates(a.center, a.radius, b, min_gap);
    }
    if (!a.is_circle && b.is_circle) {
        return circle_polygon_violates(b.center, b.radius, a, min_gap);
    }

    // Polygon vs polygon with edge-AABB pruning and early exit
    const double gap_sq = min_gap * min_gap;
    const size_t na = a.verts.size();
    const size_t nb = b.verts.size();

    for (size_t i = 0; i < na; ++i) {
        const BBox& ea = a.edge_boxes[i];
        if (!ea.intersects_expanded(b.bbox, min_gap)) continue;
        const Point& a1 = a.verts[i];
        const Point& a2 = a.verts[(i + 1) % na];
        for (size_t j = 0; j < nb; ++j) {
            const BBox& eb = b.edge_boxes[j];
            if (!ea.intersects_expanded(eb, min_gap)) continue;
            const double dsq = segment_to_segment_dist_sq(a1, a2, b.verts[j], b.verts[(j + 1) % nb]);
            if (dsq < gap_sq) return true;
        }
    }

    // No pair of edges is within min_gap; check strict containment
    if (a.bbox.intersects_expanded(b.bbox, 0.0)) {
        if (point_in_polygon(a.verts[0], b.verts, 1e-12)) return true;
        if (point_in_polygon(b.verts[0], a.verts, 1e-12)) return true;
    }
    return false;
}

double rigid_fit_official(const std::vector<Point>& P,
                          const std::vector<Point>& Q,
                          std::vector<Point>& out_Q_hat,
                          double& out_angle_rad,
                          Point& out_translation) {
    const size_t m = P.size();
    if (m < 3 || Q.size() != m) {
        out_Q_hat.clear();
        return std::numeric_limits<double>::infinity();
    }

    const Point p_bar = compute_vertex_mean(P);
    const Point q_bar = compute_vertex_mean(Q);

    // Complex dot sum: z = sum (q_i - q_bar) * conj(p_i - p_bar)
    double zr = 0.0;
    double zi = 0.0;
    for (size_t i = 0; i < m; ++i) {
        const double px = P[i].x - p_bar.x;
        const double py = P[i].y - p_bar.y;
        const double qx = Q[i].x - q_bar.x;
        const double qy = Q[i].y - q_bar.y;
        zr += qx * px + qy * py;
        zi += qy * px - qx * py;
    }

    const double mag = std::hypot(zr, zi);
    if (mag < 1e-15 || !std::isfinite(mag)) {
        out_Q_hat.clear();
        return std::numeric_limits<double>::infinity();
    }

    const double cos_t = zr / mag;
    const double sin_t = zi / mag;
    out_angle_rad = normalize_angle(std::atan2(sin_t, cos_t));
    out_translation = {
        q_bar.x - (cos_t * p_bar.x - sin_t * p_bar.y),
        q_bar.y - (sin_t * p_bar.x + cos_t * p_bar.y),
    };

    out_Q_hat.resize(m);
    double max_err = 0.0;
    for (size_t i = 0; i < m; ++i) {
        const double dx = P[i].x - p_bar.x;
        const double dy = P[i].y - p_bar.y;
        const double hx = q_bar.x + cos_t * dx - sin_t * dy;
        const double hy = q_bar.y + sin_t * dx + cos_t * dy;
        out_Q_hat[i] = {hx, hy};
        const double err = std::hypot(hx - Q[i].x, hy - Q[i].y);
        if (err > max_err) max_err = err;
    }
    return max_err;
}

bool is_piece_proven_infeasible(const PieceType& pt, double L, double W, std::string* out_reason) {
    const double min_side = std::min(L, W);
    const double max_side = std::max(L, W);
    const double diag = std::hypot(L, W);
    const double tol = 1e-7;

    if (pt.is_circle) {
        if (2.0 * pt.radius > min_side + tol) {
            if (out_reason) *out_reason = "circle_diameter_exceeds_min_sheet_side";
            return true;
        }
        return false;
    }

    // 1. Area necessary condition (invariant under rigid rotation)
    if (pt.area > L * W + tol) {
        if (out_reason) *out_reason = "piece_area_exceeds_sheet_area";
        return true;
    }

    // 2. Diameter necessary condition: farthest pair of hull vertices cannot exceed sheet diagonal
    const auto& hull = pt.hull.empty() ? pt.vertices : pt.hull;
    double max_d2 = 0.0;
    for (size_t i = 0; i < hull.size(); ++i) {
        for (size_t j = i + 1; j < hull.size(); ++j) {
            const double d2 = dist_sq(hull[i], hull[j]);
            if (d2 > max_d2) max_d2 = d2;
        }
    }
    const double diameter = std::sqrt(max_d2);
    if (diameter > diag + tol) {
        if (out_reason) *out_reason = "piece_diameter_exceeds_sheet_diagonal";
        return true;
    }

    // 3. Minimum caliper width (exact width across all hull edge normals):
    //    For ANY rotation, the projection onto the sheet's shorter axis has width >= min_caliper_width.
    if (hull.size() >= 3) {
        double min_width = std::numeric_limits<double>::infinity();
        const size_t hn = hull.size();
        for (size_t i = 0; i < hn; ++i) {
            const Point& a = hull[i];
            const Point& b = hull[(i + 1) % hn];
            const double dx = b.x - a.x;
            const double dy = b.y - a.y;
            const double len = std::hypot(dx, dy);
            if (len < 1e-12) continue;
            // Unit normal perpendicular to edge (a, b)
            const double nx = -dy / len;
            const double ny = dx / len;
            double lo = std::numeric_limits<double>::infinity();
            double hi = -std::numeric_limits<double>::infinity();
            for (const auto& p : hull) {
                const double proj = p.x * nx + p.y * ny;
                if (proj < lo) lo = proj;
                if (proj > hi) hi = proj;
            }
            const double w = hi - lo;
            if (w < min_width) min_width = w;
        }
        if (min_width > min_side + tol) {
            if (out_reason) *out_reason = "piece_min_width_exceeds_min_sheet_side";
            return true;
        }
        // Also necessary: minimum caliper width cannot exceed max_side (already implied by min_side)
        (void)max_side;
    }
    return false;
}

bool find_continuous_fitting_angle(const PieceType& pt, double L, double W, double& out_angle_rad) {
    if (pt.is_circle) {
        if (2.0 * pt.radius <= std::min(L, W) + 1e-9) {
            out_angle_rad = 0.0;
            return true;
        }
        return false;
    }

    const auto& hull = pt.hull.empty() ? pt.vertices : pt.hull;
    // Measure max(w - L, h - W) at rotation angle `ang`; <= 0 means fits!
    auto excess_at = [&](double ang) -> double {
        const double c = std::cos(ang);
        const double s = std::sin(ang);
        double min_x = std::numeric_limits<double>::infinity();
        double min_y = std::numeric_limits<double>::infinity();
        double max_x = -std::numeric_limits<double>::infinity();
        double max_y = -std::numeric_limits<double>::infinity();
        for (const auto& p : hull) {
            const double rx = p.x * c - p.y * s;
            const double ry = p.x * s + p.y * c;
            if (rx < min_x) min_x = rx;
            if (rx > max_x) max_x = rx;
            if (ry < min_y) min_y = ry;
            if (ry > max_y) max_y = ry;
        }
        return std::max((max_x - min_x) - L, (max_y - min_y) - W);
    };

    // 1. Check all precomputed variants first
    for (const auto& var : pt.variants) {
        if (var.width <= L + 1e-9 && var.height <= W + 1e-9) {
            out_angle_rad = var.angle_rad;
            return true;
        }
    }

    // 2. Coarse 0.5-deg sweep over [0, 180 deg) — catches narrow diagonal-only rectangles!
    const int steps = 360;
    double best_ang = 0.0;
    double best_exc = std::numeric_limits<double>::infinity();
    for (int i = 0; i < steps; ++i) {
        const double ang = kPi * static_cast<double>(i) / static_cast<double>(steps);
        const double e = excess_at(ang);
        if (e < best_exc) {
            best_exc = e;
            best_ang = ang;
            if (best_exc <= -1e-6) {
                out_angle_rad = normalize_angle(ang);
                return true;
            }
        }
    }

    // 3. Golden-section local refinement around best_ang (+/- 1 deg)
    double lo = best_ang - (kPi / 180.0);
    double hi = best_ang + (kPi / 180.0);
    constexpr double kPhi = 0.6180339887498949;
    double c1 = hi - kPhi * (hi - lo);
    double c2 = lo + kPhi * (hi - lo);
    double f1 = excess_at(c1);
    double f2 = excess_at(c2);
    for (int it = 0; it < 40; ++it) {
        if (f1 < f2) {
            hi = c2;
            c2 = c1;
            f2 = f1;
            c1 = hi - kPhi * (hi - lo);
            f1 = excess_at(c1);
        } else {
            lo = c1;
            c1 = c2;
            f1 = f2;
            c2 = lo + kPhi * (hi - lo);
            f2 = excess_at(c2);
        }
    }
    const double final_ang = (f1 < f2) ? c1 : c2;
    const double final_exc = std::min(f1, f2);
    if (final_exc <= 1e-9) {
        out_angle_rad = normalize_angle(final_ang);
        return true;
    }

    // Also try +90 deg rotated version (in case L != W and min_exc aligned opposite)
    const double ang90 = normalize_angle(final_ang + 0.5 * kPi);
    if (excess_at(ang90) <= 1e-9) {
        out_angle_rad = ang90;
        return true;
    }
    return false;
}

static bool is_strictly_convex_polygon(const std::vector<Point>& verts) {
    const size_t n = verts.size();
    if (n < 3) return false;
    const double sarea = signed_area(verts);
    const double sgn = (sarea >= 0.0) ? 1.0 : -1.0;
    for (size_t i = 0; i < n; ++i) {
        const Point& a = verts[i];
        const Point& b = verts[(i + 1) % n];
        const Point& c = verts[(i + 2) % n];
        if (sgn * cross3(a, b, c) < -1e-7) return false;
    }
    return true;
}

void compute_proven_upper_bounds(Instance& inst, double gap) {
    if (inst.set_area <= 0.0 || inst.pieces.empty()) {
        inst.n_upper = 0;
        inst.proven_upper_bound = 0;
        inst.upper_bound_method = "empty";
        return;
    }

    // Rigorous official checker acceptance domain tolerances (kOfficialEps = 1e-6 mm):
    // A piece may sit at [-eps, L+eps] x [-eps, W+eps] and pairwise gap may be >= max(0, gap - eps).
    const double L_eff = inst.L + 2.0 * kOfficialEps;
    const double W_eff = inst.W + 2.0 * kOfficialEps;
    const double gap_eff = std::max(0.0, gap - kOfficialEps);

    // 1. Raw Area Upper Bound: floor(L*W / A_set) (report nominal L*W for official WA math,
    //    use L_eff*W_eff for proven_upper_bound so tolerance-borderline sets are never excluded!).
    const double nominal_ratio = inst.fabric_area() / inst.set_area;
    inst.n_upper = (nominal_ratio > 2e9) ? 2000000000 : std::max(0, static_cast<int>(std::floor(nominal_ratio + 1e-12)));
    const double raw_eff_ratio = (L_eff * W_eff) / inst.set_area;
    const int area_ub = (raw_eff_ratio > 2e9) ? 2000000000 : static_cast<int>(std::floor(raw_eff_ratio + 1e-9));
    inst.proven_upper_bound = std::max(0, area_ub);
    inst.upper_bound_method = "area";

    // 2. Boundary-Exact Steiner Clearance-Aware Area Bound (tolerance-safe)
    //    Expand every piece by r = gap_eff/2. Expanded shapes are strictly interior-disjoint
    //    inside [-eps-r, L+eps+r] x [-eps-r, W+eps+r], area (L_eff + gap_eff) * (W_eff + gap_eff).
    //    Circles: exact pi * (R + r)^2.
    //    Strictly verified convex polygons: exact Steiner formula A + r*P + pi*r^2.
    //    Concave polygons: conservative lower bound A (never overestimates!).
    if (gap_eff > 0.0) {
        const double r = 0.5 * gap_eff;
        double exp_set_area = 0.0;
        bool any_expanded = false;
        for (const auto& pt : inst.pieces) {
            double ea = pt.area;
            if (pt.is_circle) {
                ea = kPi * (pt.radius + r) * (pt.radius + r);
                any_expanded = true;
            } else if (pt.concavity_ratio >= 1.0 - 1e-9 && is_strictly_convex_polygon(pt.vertices)) {
                ea = pt.area + r * pt.perimeter + kPi * r * r;
                any_expanded = true;
            }
            exp_set_area += ea * static_cast<double>(pt.quantity);
        }
        if (any_expanded && exp_set_area > 0.0) {
            const double exp_sheet = (L_eff + gap_eff) * (W_eff + gap_eff);
            const double ratio = exp_sheet / exp_set_area;
            const int steiner_ub = (ratio > 2e9) ? 2000000000 : static_cast<int>(std::floor(ratio + 1e-9));
            if (steiner_ub < inst.proven_upper_bound) {
                inst.proven_upper_bound = std::max(0, steiner_ub);
                inst.upper_bound_method = "steiner_clearance_area";
            }
        }
    }

    // 3. Oler's Theorem (1961) for Identical Circles in a Rectangle (tolerance-safe)
    //    For centers in compact convex K = [R-eps, L-R+eps] x [R-eps, W-R+eps] with pairwise dist >= d = 2R + gap_eff:
    //    |X| <= Area(K) / ((sqrt(3)/2) * d^2) + Perim(K) / (2*d) + 1
    if (inst.pieces.size() == 1 && inst.pieces[0].is_circle && inst.pieces[0].quantity > 0) {
        const double R = inst.pieces[0].radius;
        const int qty = inst.pieces[0].quantity;
        const double kw = L_eff - 2.0 * R;
        const double kh = W_eff - 2.0 * R;
        if (kw < -1e-9 || kh < -1e-9) {
            inst.proven_upper_bound = 0;
            inst.upper_bound_method = "circle_exceeds_sheet";
            return;
        }
        const double w_clamped = std::max(0.0, kw);
        const double h_clamped = std::max(0.0, kh);
        const double d = 2.0 * R + gap_eff;
        const double area_k = w_clamped * h_clamped;
        const double perim_k = 2.0 * (w_clamped + h_clamped);
        constexpr double kSqrt3Over2 = 0.86602540378443864676;
        const double oler_circles = area_k / (kSqrt3Over2 * d * d) + perim_k / (2.0 * d) + 1.0;
        const int64_t max_c = (oler_circles > 2e9) ? 2000000000LL : static_cast<int64_t>(std::floor(oler_circles + 1e-9));
        const int oler_sets = static_cast<int>(max_c / qty);
        if (oler_sets < inst.proven_upper_bound) {
            inst.proven_upper_bound = std::max(0, oler_sets);
            inst.upper_bound_method = "oler_1961_circles";
        }
    }
}

} // namespace nestra
