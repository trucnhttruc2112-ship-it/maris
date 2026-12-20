#include "nestra/validator.hpp"

#include "nestra/geometry.hpp"
#include "nestra/io.hpp"
#include "nestra/spatial.hpp"

#include <cmath>
#include <map>
#include <nlohmann/json.hpp>
#include <sstream>
#include <unordered_map>

namespace nestra {

using json = nlohmann::json;

static ValidationResult evaluate_transformed(const Instance& inst,
                                             const std::vector<TransformedPiece>& tps,
                                             const std::vector<int>& set_ids,
                                             std::vector<Violation> violations,
                                             double gap,
                                             double eps) {
    ValidationResult res;
    res.placement_count = static_cast<int>(tps.size());
    res.violations = std::move(violations);

    const double eff_gap = std::max(0.0, gap - eps);

    // 1. Bounds check
    bool any_violation = !res.violations.empty();
    constexpr size_t kMaxStoredViolations = 100;
    for (size_t i = 0; i < tps.size(); ++i) {
        const auto& tp = tps[i];
        const auto& pt = inst.pieces[tp.piece_type_idx];
        if (!std::isfinite(tp.bbox.min_x) || !std::isfinite(tp.bbox.min_y) ||
            !std::isfinite(tp.bbox.max_x) || !std::isfinite(tp.bbox.max_y)) {
            any_violation = true;
            if (res.violations.size() < kMaxStoredViolations) {
                res.violations.push_back({"NON_FINITE", "Non-finite coordinates", static_cast<int>(i), -1, set_ids[i], pt.id, 0.0});
            }
        } else if (!tp.bbox.inside(inst.L, inst.W, eps)) {
            any_violation = true;
            if (res.violations.size() < kMaxStoredViolations) {
                std::ostringstream oss;
                oss << "Piece " << pt.id << " (set " << set_ids[i] << ") exceeds sheet bounds ["
                    << tp.bbox.min_x << "," << tp.bbox.max_x << "]x[" << tp.bbox.min_y << "," << tp.bbox.max_y << "]";
                res.violations.push_back({"OUT_OF_SHEET", oss.str(), static_cast<int>(i), -1, set_ids[i], pt.id, 0.0});
            }
        }
    }

    // 2. Pairwise clearance check using adaptive spatial grid + exact distance
    double max_piece_dim = 2.0;
    for (const auto& pt : inst.pieces) {
        const double d = pt.is_circle ? (2.0 * pt.radius) : pt.mbb_major;
        if (d > max_piece_dim) max_piece_dim = d;
    }
    const double cell = std::clamp(max_piece_dim + gap + 1.0, 2.0 * gap + 2.0,
                                   std::max(2.0 * gap + 2.0, std::min(inst.L, inst.W) / 4.0));
    SpatialGrid grid(cell, gap + 0.5);
    std::vector<int> neighbors;
    for (size_t i = 0; i < tps.size(); ++i) {
        grid.query(tps[i].bbox, gap + 0.5, neighbors);
        for (int j : neighbors) {
            if (j >= static_cast<int>(i)) continue;
            if (!tps[i].bbox.intersects_expanded(tps[j].bbox, gap)) continue;
            const double d = piece_distance(tps[i], tps[j]);
            if (d < eff_gap) {
                any_violation = true;
                if (res.violations.size() < kMaxStoredViolations) {
                    std::ostringstream oss;
                    oss << "Clearance violation between placement " << j << " ("
                        << inst.pieces[tps[j].piece_type_idx].id << ", set " << set_ids[j]
                        << ") and " << i << " (" << inst.pieces[tps[i].piece_type_idx].id
                        << ", set " << set_ids[i] << "): dist=" << d << " mm < " << eff_gap << " mm";
                    res.violations.push_back({"GAP_VIOLATION", oss.str(), j, static_cast<int>(i), set_ids[i],
                                              inst.pieces[tps[i].piece_type_idx].id, d});
                }
            }
        }
        grid.insert(static_cast<int>(i), tps[i].bbox);
    }

    // 3. Complete set multiplicity check (O(N) flat array fast-path for contiguous set_ids, else map)
    int max_sid = -1;
    int min_sid = 0;
    bool has_neg_sid = false;
    for (size_t i = 0; i < tps.size(); ++i) {
        const int sid = set_ids[i];
        if (sid < 0) {
            has_neg_sid = true;
            any_violation = true;
            if (res.violations.size() < kMaxStoredViolations) {
                res.violations.push_back({"INVALID_SET_ID", "Negative set_id", static_cast<int>(i), -1, sid,
                                          inst.pieces[tps[i].piece_type_idx].id, static_cast<double>(sid)});
            }
            continue;
        }
        if (sid > max_sid) max_sid = sid;
        if (i == 0 || sid < min_sid) min_sid = sid;
    }

    int complete_sets = 0;
    const size_t ntypes = inst.pieces.size();
    const bool use_flat = !has_neg_sid && max_sid >= 0 &&
                          static_cast<int64_t>(max_sid + 1) <= static_cast<int64_t>(tps.size()) + 1024 &&
                          static_cast<int64_t>(max_sid + 1) * static_cast<int64_t>(ntypes) <= 20000000LL;
    if (use_flat && !tps.empty()) {
        std::vector<uint8_t> seen_sid(static_cast<size_t>(max_sid + 1), 0);
        std::vector<int> flat_counts(static_cast<size_t>(max_sid + 1) * ntypes, 0);
        for (size_t i = 0; i < tps.size(); ++i) {
            const int sid = set_ids[i];
            seen_sid[sid] = 1;
            flat_counts[static_cast<size_t>(sid) * ntypes + tps[i].piece_type_idx]++;
        }
        for (int sid = min_sid; sid <= max_sid; ++sid) {
            if (!seen_sid[sid]) continue;
            bool complete = true;
            for (size_t t = 0; t < ntypes; ++t) {
                const int c = flat_counts[static_cast<size_t>(sid) * ntypes + t];
                if (c != inst.pieces[t].quantity) {
                    complete = false;
                    any_violation = true;
                    if (res.violations.size() < kMaxStoredViolations) {
                        std::ostringstream oss;
                        oss << "Set " << sid << " piece " << inst.pieces[t].id
                            << " has count " << c << " (expected " << inst.pieces[t].quantity << ")";
                        res.violations.push_back({"INCOMPLETE_KIT", oss.str(), -1, -1, sid, inst.pieces[t].id,
                                                  static_cast<double>(c)});
                    }
                }
            }
            if (complete) complete_sets++;
        }
    } else if (!tps.empty()) {
        std::map<int, std::vector<int>> set_counts;
        for (size_t i = 0; i < tps.size(); ++i) {
            const int sid = set_ids[i];
            if (sid < 0) continue;
            auto& counts = set_counts[sid];
            if (counts.empty()) counts.assign(ntypes, 0);
            counts[tps[i].piece_type_idx]++;
        }
        for (const auto& [sid, counts] : set_counts) {
            bool complete = true;
            for (size_t t = 0; t < ntypes; ++t) {
                if (counts[t] != inst.pieces[t].quantity) {
                    complete = false;
                    any_violation = true;
                    if (res.violations.size() < kMaxStoredViolations) {
                        std::ostringstream oss;
                        oss << "Set " << sid << " piece " << inst.pieces[t].id
                            << " has count " << counts[t] << " (expected " << inst.pieces[t].quantity << ")";
                        res.violations.push_back({"INCOMPLETE_KIT", oss.str(), -1, -1, sid, inst.pieces[t].id,
                                                  static_cast<double>(counts[t])});
                    }
                }
            }
            if (complete) complete_sets++;
        }
    }

    // Official penalty rule: if ANY violation exists, valid=false, n=0, WA=L*W, util=0
    if (!any_violation) {
        res.valid = true;
        res.num_sets = complete_sets;
        res.waste_area = std::max(0.0, inst.fabric_area() - static_cast<double>(complete_sets) * inst.set_area);
        res.utilization = (inst.fabric_area() > 0.0)
                              ? (static_cast<double>(complete_sets) * inst.set_area / inst.fabric_area())
                              : 0.0;
    } else {
        res.valid = false;
        res.num_sets = 0;
        res.waste_area = inst.fabric_area();
        res.utilization = 0.0;
    }
    return res;
}

ValidationResult validate_solution(const Instance& inst,
                                   const Solution& sol,
                                   double gap,
                                   double eps) {
    std::vector<TransformedPiece> tps;
    std::vector<int> set_ids;
    std::vector<Violation> violations;
    tps.reserve(sol.placements.size());
    set_ids.reserve(sol.placements.size());

    for (size_t i = 0; i < sol.placements.size(); ++i) {
        const auto& pl = sol.placements[i];
        if (pl.piece_type_idx < 0 || static_cast<size_t>(pl.piece_type_idx) >= inst.pieces.size()) {
            violations.push_back({"UNKNOWN_PIECE", "Invalid piece_type_idx", static_cast<int>(i), -1, pl.set_id, "", 0.0});
            continue;
        }
        if (!std::isfinite(pl.angle_rad) || !std::isfinite(pl.tx) || !std::isfinite(pl.ty)) {
            violations.push_back({"NON_FINITE", "Non-finite placement transform", static_cast<int>(i), -1, pl.set_id,
                                  inst.pieces[pl.piece_type_idx].id, 0.0});
            continue;
        }
        tps.push_back(transform_placement(inst, pl, static_cast<int>(i)));
        set_ids.push_back(pl.set_id);
    }

    return evaluate_transformed(inst, tps, set_ids, std::move(violations), gap, eps);
}

ValidationResult validate_output_json_string(const Instance& inst,
                                             const std::string& json_str,
                                             double gap,
                                             double eps) {
    ValidationResult err_res;
    err_res.valid = false;
    err_res.num_sets = 0;
    err_res.waste_area = inst.fabric_area();
    err_res.utilization = 0.0;

    json root;
    try {
        root = json::parse(json_str);
    } catch (const std::exception& e) {
        err_res.violations.push_back({"INVALID_JSON", std::string("JSON parse error: ") + e.what(), -1, -1, -1, "", 0.0});
        return err_res;
    }

    if (!root.is_object() || !root.contains("placements") || !root["placements"].is_array()) {
        err_res.violations.push_back({"INVALID_SCHEMA", "Root must be object containing array 'placements'", -1, -1, -1, "", 0.0});
        return err_res;
    }

    std::unordered_map<std::string, int> id_map;
    for (size_t i = 0; i < inst.pieces.size(); ++i) {
        id_map[inst.pieces[i].id] = static_cast<int>(i);
    }

    const auto& arr = root["placements"];
    std::vector<TransformedPiece> tps;
    std::vector<int> set_ids;
    std::vector<Violation> violations;
    tps.reserve(arr.size());
    set_ids.reserve(arr.size());

    for (size_t i = 0; i < arr.size(); ++i) {
        const auto& item = arr[i];
        if (!item.is_object() || !item.contains("set_id") || !item.contains("piece_id")) {
            violations.push_back({"INVALID_SCHEMA", "Placement missing set_id or piece_id", static_cast<int>(i), -1, -1, "", 0.0});
            continue;
        }
        if (!item["set_id"].is_number_integer()) {
            violations.push_back({"INVALID_SET_ID", "set_id must be integer", static_cast<int>(i), -1, -1, "", 0.0});
            continue;
        }
        const int sid = item["set_id"].get<int>();
        if (!item["piece_id"].is_string()) {
            violations.push_back({"UNKNOWN_PIECE", "piece_id must be string", static_cast<int>(i), -1, sid, "", 0.0});
            continue;
        }
        const std::string pid = item["piece_id"].get<std::string>();
        auto it = id_map.find(pid);
        if (it == id_map.end()) {
            violations.push_back({"UNKNOWN_PIECE", "Unknown piece_id: " + pid, static_cast<int>(i), -1, sid, pid, 0.0});
            continue;
        }
        const PieceType& pt = inst.pieces[it->second];

        if (pt.is_circle) {
            if (!item.contains("center") || !item["center"].is_array() || item["center"].size() != 2 ||
                !item["center"][0].is_number() || !item["center"][1].is_number()) {
                violations.push_back({"INVALID_CIRCLE", "Circle must contain center: [x, y]", static_cast<int>(i), -1, sid, pid, 0.0});
                continue;
            }
            const double cx = item["center"][0].get<double>();
            const double cy = item["center"][1].get<double>();
            if (!std::isfinite(cx) || !std::isfinite(cy)) {
                violations.push_back({"NON_FINITE", "Circle center not finite", static_cast<int>(i), -1, sid, pid, 0.0});
                continue;
            }
            tps.push_back(transform_piece(pt, 0.0, cx, cy, static_cast<int>(i)));
            set_ids.push_back(sid);
        } else {
            if (!item.contains("vertices") || !item["vertices"].is_array()) {
                violations.push_back({"MISSING_VERTICES", "Polygon must contain vertices array", static_cast<int>(i), -1, sid, pid, 0.0});
                continue;
            }
            const auto& varr = item["vertices"];
            if (varr.size() != pt.vertices.size()) {
                std::ostringstream oss;
                oss << "Vertex count mismatch for " << pid << ": got " << varr.size() << ", expected " << pt.vertices.size();
                violations.push_back({"VERTEX_COUNT_MISMATCH", oss.str(), static_cast<int>(i), -1, sid, pid, static_cast<double>(varr.size())});
                continue;
            }
            std::vector<Point> Q;
            Q.reserve(varr.size());
            bool v_ok = true;
            for (const auto& vp : varr) {
                if (!vp.is_array() || vp.size() != 2 || !vp[0].is_number() || !vp[1].is_number()) {
                    v_ok = false;
                    break;
                }
                const double vx = vp[0].get<double>();
                const double vy = vp[1].get<double>();
                if (!std::isfinite(vx) || !std::isfinite(vy)) {
                    v_ok = false;
                    break;
                }
                Q.emplace_back(vx, vy);
            }
            if (!v_ok) {
                violations.push_back({"INVALID_VERTICES", "Vertices must be finite [x, y] pairs", static_cast<int>(i), -1, sid, pid, 0.0});
                continue;
            }

            std::vector<Point> Q_hat;
            double fit_angle = 0.0;
            Point fit_trans;
            const double max_err = rigid_fit_official(pt.vertices, Q, Q_hat, fit_angle, fit_trans);
            if (!std::isfinite(max_err) || max_err > eps) {
                std::ostringstream oss;
                oss << "Rigid transform violation for " << pid << " (set " << sid
                    << "): max vertex deviation=" << max_err << " mm > " << eps << " mm (possible reflection/scaling/reordering)";
                violations.push_back({"RIGID_FIT_FAIL", oss.str(), static_cast<int>(i), -1, sid, pid, max_err});
                continue;
            }

            // Reconstructed exact rigid geometry for all subsequent checks (matching official checker)
            TransformedPiece tp;
            tp.piece_type_idx = pt.index;
            tp.placement_idx = static_cast<int>(i);
            tp.is_circle = false;
            tp.verts = std::move(Q_hat);
            tp.bbox = compute_bbox(tp.verts);
            tp.edge_boxes.resize(tp.verts.size());
            for (size_t e = 0; e < tp.verts.size(); ++e) {
                const Point& a = tp.verts[e];
                const Point& b = tp.verts[(e + 1) % tp.verts.size()];
                tp.edge_boxes[e] = {std::min(a.x, b.x), std::min(a.y, b.y), std::max(a.x, b.x), std::max(a.y, b.y)};
            }
            tps.push_back(std::move(tp));
            set_ids.push_back(sid);
        }
    }

    return evaluate_transformed(inst, tps, set_ids, std::move(violations), gap, eps);
}

bool validate_serialized_solution(const Instance& inst,
                                  const Solution& sol,
                                  ValidationResult* out_result,
                                  double gap,
                                  double eps) {
    // Full JSON string round-trip for normal layouts (<= 50,000 placements).
    // For massive layouts (> 50,000 placements, e.g. 1.15M radius-1 circles), validate exact
    // 9-decimal rounded world coordinates directly without allocating a gigabyte JSON DOM!
    if (sol.placements.size() <= 50000) {
        const std::string json_str = serialize_solution_json(inst, sol, false);
        ValidationResult vr = validate_output_json_string(inst, json_str, gap, eps);
        const bool ok = vr.valid;
        if (out_result) *out_result = std::move(vr);
        return ok;
    }

    auto round9 = [](double v) -> double { return std::round(v * 1e9) * 1e-9; };
    std::vector<TransformedPiece> tps;
    std::vector<int> set_ids;
    std::vector<Violation> violations;
    tps.reserve(sol.placements.size());
    set_ids.reserve(sol.placements.size());
    for (size_t i = 0; i < sol.placements.size(); ++i) {
        const auto& pl = sol.placements[i];
        if (pl.piece_type_idx < 0 || static_cast<size_t>(pl.piece_type_idx) >= inst.pieces.size()) {
            violations.push_back({"UNKNOWN_PIECE", "Invalid piece_type_idx", static_cast<int>(i), -1, pl.set_id, "", 0.0});
            continue;
        }
        if (!std::isfinite(pl.angle_rad) || !std::isfinite(pl.tx) || !std::isfinite(pl.ty)) {
            violations.push_back({"NON_FINITE", "Non-finite placement transform", static_cast<int>(i), -1, pl.set_id,
                                  inst.pieces[pl.piece_type_idx].id, 0.0});
            continue;
        }
        TransformedPiece tp = transform_placement(inst, pl, static_cast<int>(i));
        if (tp.is_circle) {
            tp.center.x = round9(tp.center.x);
            tp.center.y = round9(tp.center.y);
            tp.bbox = {tp.center.x - tp.radius, tp.center.y - tp.radius,
                       tp.center.x + tp.radius, tp.center.y + tp.radius};
        } else {
            for (auto& v : tp.verts) {
                v.x = round9(v.x);
                v.y = round9(v.y);
            }
            tp.bbox = compute_bbox(tp.verts);
            tp.edge_boxes.resize(tp.verts.size());
            for (size_t e = 0; e < tp.verts.size(); ++e) {
                const Point& a = tp.verts[e];
                const Point& b = tp.verts[(e + 1) % tp.verts.size()];
                tp.edge_boxes[e] = {std::min(a.x, b.x), std::min(a.y, b.y), std::max(a.x, b.x), std::max(a.y, b.y)};
            }
        }
        tps.push_back(std::move(tp));
        set_ids.push_back(pl.set_id);
    }

    ValidationResult vr = evaluate_transformed(inst, tps, set_ids, std::move(violations), gap, eps);
    const bool ok = vr.valid;
    if (out_result) *out_result = std::move(vr);
    return ok;
}

} // namespace nestra
