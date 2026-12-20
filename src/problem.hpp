// NESTRA Ultimate - common problem representation (original geometry, never rasterised here).
#pragma once
#include <cmath>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "minijson.hpp"

namespace nestra {

constexpr double PI = 3.14159265358979323846;
constexpr double GAP = 1.0;     // official kerf
constexpr double EPS = 1e-6;    // official tolerance

struct Pt { double x, y; };

struct PieceType {
    std::string id;
    int qty = 1;
    bool circle = false;
    double r = 0;
    std::vector<Pt> v;        // original vertices (CCW per spec, but we never assume)
    double area = 0;          // original geometric area
    double diam = 0;          // max distance between two vertices (rotation-invariant extent)
};

struct Instance {
    double L = 0, W = 0;
    std::vector<PieceType> types;
    double setArea = 0;
    int piecesPerSet = 0;
};

inline double signedArea(const std::vector<Pt>& v) {
    double s = 0;
    for (size_t i = 0, j = v.size() - 1; i < v.size(); j = i++) s += v[j].x * v[i].y - v[i].x * v[j].y;
    return s / 2;
}

inline Instance parseInstanceText(const std::string& text) {
    using namespace minijson;
    Value root = parse(text);
    Instance in;
    in.L = root.at("L").num();
    in.W = root.at("W").num();
    for (const Value& p : root.at("pieces").arr()) {
        PieceType t;
        t.id = p.at("id").str();
        t.qty = (int)std::llround(p.at("quantity").num());
        if (p.has("radius")) {
            t.circle = true;
            t.r = p.at("radius").num();
            t.area = PI * t.r * t.r;
            t.diam = 2 * t.r;
        } else {
            for (const Value& q : p.at("vertices").arr()) t.v.push_back({q.arr().at(0).num(), q.arr().at(1).num()});
            if (t.v.size() < 3) throw std::runtime_error("polygon with <3 vertices: " + t.id);
            t.area = std::fabs(signedArea(t.v));
            double d2 = 0;
            for (size_t i = 0; i < t.v.size(); i++)
                for (size_t j = i + 1; j < t.v.size(); j++) {
                    double dx = t.v[i].x - t.v[j].x, dy = t.v[i].y - t.v[j].y;
                    d2 = std::max(d2, dx * dx + dy * dy);
                }
            t.diam = std::sqrt(d2);
        }
        if (t.qty < 0) throw std::runtime_error("negative quantity");
        in.types.push_back(std::move(t));
    }
    for (auto& t : in.types) { in.setArea += t.area * t.qty; in.piecesPerSet += t.qty; }
    return in;
}

inline std::string readFile(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

inline Instance loadInstance(const std::string& path) { return parseInstanceText(readFile(path)); }

// One placed piece in official output terms.
struct Placement {
    long long setId = 0;
    bool setIdInteger = true;
    std::string pieceId;
    bool isCircle = false;          // has "center"
    std::vector<Pt> pts;            // vertices or {center}
};

struct Layout { std::vector<Placement> placements; };

} // namespace nestra
