#include "nestra/io.hpp"

#include "nestra/geometry.hpp"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <nlohmann/json.hpp>
#include <sstream>
#include <stdexcept>
#ifdef _WIN32
#include <windows.h>
#endif

namespace nestra {

using json = nlohmann::json;

Instance parse_instance_json(const std::string& json_str) {
    json root = json::parse(json_str);
    Instance inst;
    inst.L = root.contains("L") ? root["L"].get<double>() : 6000.0;
    inst.W = root.contains("W") ? root["W"].get<double>() : 1500.0;
    if (inst.L <= 0.0 || inst.W <= 0.0 || !std::isfinite(inst.L) || !std::isfinite(inst.W)) {
        throw std::runtime_error("Invalid fabric dimensions L, W");
    }
    if (!root.contains("pieces") || !root["pieces"].is_array()) {
        throw std::runtime_error("Input JSON must contain 'pieces' array");
    }

    int idx = 0;
    for (const auto& p : root["pieces"]) {
        PieceType pt;
        pt.index = idx++;
        pt.id = p.at("id").get<std::string>();
        pt.quantity = p.contains("quantity") ? p["quantity"].get<int>() : 1;
        if (pt.quantity <= 0) {
            throw std::runtime_error("Piece quantity must be positive: " + pt.id);
        }

        if (p.contains("radius")) {
            pt.is_circle = true;
            pt.radius = p["radius"].get<double>();
            if (pt.radius < 1.0 || !std::isfinite(pt.radius)) {
                throw std::runtime_error("Invalid circle radius: " + pt.id);
            }
        } else if (p.contains("vertices") && p["vertices"].is_array()) {
            pt.is_circle = false;
            for (const auto& v : p["vertices"]) {
                pt.vertices.emplace_back(v.at(0).get<double>(), v.at(1).get<double>());
            }
            if (pt.vertices.size() < 3) {
                throw std::runtime_error("Polygon has fewer than 3 vertices: " + pt.id);
            }
        } else {
            throw std::runtime_error("Piece must have 'vertices' or 'radius': " + pt.id);
        }

        analyze_piece_type(pt, 12);
        inst.set_area += pt.area * static_cast<double>(pt.quantity);
        inst.total_pieces_per_set += pt.quantity;
        inst.pieces.push_back(std::move(pt));
    }

    compute_proven_upper_bounds(inst, kOfficialGap);
    return inst;
}

Instance load_instance_file(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        throw std::runtime_error("Failed to open input file: " + path);
    }
    std::ostringstream oss;
    oss << ifs.rdbuf();
    return parse_instance_json(oss.str());
}

std::string serialize_solution_json(const Instance& inst, const Solution& sol, bool pretty) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(9);
    if (pretty) {
        oss << "{\n  \"placements\": [";
    } else {
        oss << "{\"placements\":[";
    }

    for (size_t i = 0; i < sol.placements.size(); ++i) {
        if (i > 0) oss << ",";
        const auto& pl = sol.placements[i];
        const auto& pt = inst.pieces[pl.piece_type_idx];
        const auto tp = transform_placement(inst, pl, static_cast<int>(i));

        if (pretty) oss << "\n    ";
        oss << "{\"set_id\":" << pl.set_id << ",\"piece_id\":";
        oss << json(pt.id).dump();
        if (pt.is_circle) {
            oss << ",\"center\":[" << tp.center.x << "," << tp.center.y << "]}";
        } else {
            oss << ",\"vertices\":[";
            for (size_t k = 0; k < tp.verts.size(); ++k) {
                if (k > 0) oss << ",";
                oss << "[" << tp.verts[k].x << "," << tp.verts[k].y << "]";
            }
            oss << "]}";
        }
    }

    if (pretty) {
        if (!sol.placements.empty()) oss << "\n  ";
        oss << "]\n}\n";
    } else {
        oss << "]}\n";
    }
    return oss.str();
}

static void write_solution_stream(FILE* fp, const Instance& inst, const Solution& sol, bool pretty) {
    // 1 MB output buffer for ultra-fast streaming serialization of 1M+ placements with tiny RAM footprint.
    std::vector<char> io_buf(1 << 20);
    setvbuf(fp, io_buf.data(), _IOFBF, io_buf.size());

    // Pre-escape piece_id strings once
    std::vector<std::string> escaped_ids(inst.pieces.size());
    for (size_t i = 0; i < inst.pieces.size(); ++i) {
        escaped_ids[i] = json(inst.pieces[i].id).dump();
    }

    if (pretty) {
        fputs("{\n  \"placements\": [", fp);
    } else {
        fputs("{\"placements\":[", fp);
    }

    char line_buf[512];
    const size_t n = sol.placements.size();
    for (size_t i = 0; i < n; ++i) {
        if (i > 0) fputc(',', fp);
        if (pretty) fputs("\n    ", fp);
        const auto& pl = sol.placements[i];
        const auto& pt = inst.pieces[pl.piece_type_idx];
        const auto& eid = escaped_ids[pl.piece_type_idx];

        if (pt.is_circle) {
            const int len = std::snprintf(line_buf, sizeof(line_buf),
                                          "{\"set_id\":%d,\"piece_id\":%s,\"center\":[%.9f,%.9f]}",
                                          pl.set_id, eid.c_str(), pl.tx, pl.ty);
            if (len > 0 && static_cast<size_t>(len) < sizeof(line_buf)) {
                fwrite(line_buf, 1, static_cast<size_t>(len), fp);
            } else {
                std::fprintf(fp, "{\"set_id\":%d,\"piece_id\":%s,\"center\":[%.9f,%.9f]}",
                             pl.set_id, eid.c_str(), pl.tx, pl.ty);
            }
        } else {
            std::fprintf(fp, "{\"set_id\":%d,\"piece_id\":%s,\"vertices\":[", pl.set_id, eid.c_str());
            const double c = std::cos(pl.angle_rad);
            const double s = std::sin(pl.angle_rad);
            const auto& vs = pt.vertices;
            for (size_t k = 0; k < vs.size(); ++k) {
                if (k > 0) fputc(',', fp);
                const double wx = vs[k].x * c - vs[k].y * s + pl.tx;
                const double wy = vs[k].x * s + vs[k].y * c + pl.ty;
                const int len = std::snprintf(line_buf, sizeof(line_buf), "[%.9f,%.9f]", wx, wy);
                if (len > 0 && static_cast<size_t>(len) < sizeof(line_buf)) {
                    fwrite(line_buf, 1, static_cast<size_t>(len), fp);
                } else {
                    std::fprintf(fp, "[%.9f,%.9f]", wx, wy);
                }
            }
            fputs("]}", fp);
        }
    }

    if (pretty) {
        if (n > 0) fputs("\n  ", fp);
        fputs("]\n}\n", fp);
    } else {
        fputs("]}\n", fp);
    }
    fflush(fp);
}

void write_solution_file(const std::string& path, const Instance& inst, const Solution& sol, bool pretty) {
    FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) {
        throw std::runtime_error("Failed to open output file: " + path);
    }
    write_solution_stream(fp, inst, sol, pretty);
    const bool ok = (std::ferror(fp) == 0);
    std::fclose(fp);
    if (!ok) {
        throw std::runtime_error("Write error on output file: " + path);
    }
}

void write_solution_file_atomic(const std::string& path, const Instance& inst, const Solution& sol, bool pretty) {
    const std::string tmp_path = path + ".tmp";
    FILE* fp = std::fopen(tmp_path.c_str(), "wb");
    if (!fp) {
        throw std::runtime_error("Failed to open temp checkpoint file: " + tmp_path);
    }
    write_solution_stream(fp, inst, sol, pretty);
    const bool ok = (std::ferror(fp) == 0);
    std::fclose(fp);
    if (!ok) {
        throw std::runtime_error("Failed to write temp checkpoint file: " + tmp_path);
    }
#ifdef _WIN32
    if (!MoveFileExA(tmp_path.c_str(), path.c_str(), MOVEFILE_REPLACE_EXISTING | MOVEFILE_WRITE_THROUGH)) {
        std::error_code ec;
        std::filesystem::rename(tmp_path, path, ec);
        if (ec) {
            throw std::runtime_error("Failed to atomically replace checkpoint file: " + path);
        }
    }
#else
    std::error_code ec;
    std::filesystem::rename(tmp_path, path, ec);
    if (ec) {
        throw std::runtime_error("Failed to atomically replace checkpoint file: " + path);
    }
#endif
}

void emit_telemetry_json(double elapsed_sec,
                         int best_n,
                         double best_wa,
                         double utilization,
                         int n_upper,
                         const std::string& strategy,
                         uint64_t candidates_evaluated,
                         uint64_t improvements,
                         const std::string& event) {
    json j = {
        {"event", event},
        {"elapsed_sec", elapsed_sec},
        {"best_n", best_n},
        {"best_wa", best_wa},
        {"utilization", utilization},
        {"n_upper", n_upper},
        {"strategy", strategy},
        {"candidates_evaluated", candidates_evaluated},
        {"improvements", improvements},
    };
    std::cerr << j.dump() << std::endl;
}

} // namespace nestra
