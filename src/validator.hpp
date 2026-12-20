// NESTRA Ultimate - independent exact vector validator reproducing the official checker rules:
//  * best-fit rigid transform (vertex means + complex rotation), every submitted vertex within 1e-6 of the fit
//  * all later checks on the fitted copy (exact rotated original), containment in [-eps, L+eps] x [-eps, W+eps]
//  * Euclidean clearance >= 1 - eps for every pair (poly-poly, poly-circle, circle-circle), incl. containment
//  * integer set_id, every set has exactly `quantity` pieces of each type, n = number of distinct set_ids
// Uses a uniform-grid spatial index so >1e6 placements are validated in seconds. No rasters, no offsets.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
#include "problem.hpp"
#include "minijson.hpp"

namespace nestra {

struct CompactPlacement {
    long long setId = 0;
    int type = -1;          // index into Instance::types, -1 = unknown id
    bool setIdOk = true;    // integer & finite
    bool isCircle = false;
    unsigned off = 0, cnt = 0;  // into pts
};

struct CompactLayout {
    std::vector<CompactPlacement> pl;
    std::vector<Pt> pts;
    std::vector<std::string> unknownIds;
};

// ---------------------------------------------------------------- streaming parser for official output
struct LayoutParser {
    const char* p; const char* e;
    const Instance& in;
    std::unordered_map<std::string, int> idx;
    CompactLayout out;
    LayoutParser(const std::string& t, const Instance& inst) : p(t.data()), e(t.data() + t.size()), in(inst) {
        for (size_t i = 0; i < in.types.size(); i++) idx[in.types[i].id] = (int)i;
    }
    void ws() { while (p < e && (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t')) p++; }
    [[noreturn]] void fail(const char* m) { throw std::runtime_error(std::string("output json: ") + m); }
    void expect(char c) { ws(); if (p >= e || *p != c) fail("unexpected character"); p++; }
    bool peek(char c) { ws(); return p < e && *p == c; }
    std::string str() {
        // reuse the DOM string decoder for escapes
        ws();
        minijson::Parser mp(p, e);
        std::string r = mp.string(); p = mp.p;
        return r;
    }
    double num() {
        ws();
        const char* start = p;
        if (p < e && *p == '-') ++p;
        auto digit = [&] { return p < e && *p >= '0' && *p <= '9'; };
        if (!digit()) fail("number expected");
        if (*p == '0') ++p;
        else while (digit()) ++p;
        auto digits = [&] {
            if (!digit()) fail("missing digits");
            while (digit()) ++p;
        };
        if (p < e && *p == '.') { ++p; digits(); }
        if (p < e && (*p == 'e' || *p == 'E')) {
            ++p;
            if (p < e && (*p == '+' || *p == '-')) ++p;
            digits();
        }
        char* end = nullptr;
        double v = std::strtod(start, &end);
        if (end != p || !std::isfinite(v)) fail("invalid number");
        return v;
    }
    void skipValue() { minijson::Parser mp(p, e); mp.value(); p = mp.p; }
    Pt point() {
        expect('['); double x = num(); expect(','); double y = num();
        expect(']'); return {x, y};
    }
    void placement() {
        expect('{');
        CompactPlacement cp;
        bool haveSet = false, haveId = false, haveV = false, haveC = false;
        std::set<std::string> keys;
        if (peek('}')) { p++; fail("empty placement object"); }
        for (;;) {
            std::string k = str(); expect(':');
            if (!keys.insert(k).second) fail("duplicate placement field");
            if (k == "set_id") {
                ws();
                if (peek('"')) { str(); cp.setIdOk = false; }
                else {
                    double v = num();
                    cp.setIdOk = std::isfinite(v) && std::floor(v) == v && v >= 0 && std::fabs(v) < 9e15;
                    cp.setId = cp.setIdOk ? (long long)v : 0;
                }
                haveSet = true;
            } else if (k == "piece_id") {
                std::string id = str();
                auto it = idx.find(id);
                if (it == idx.end()) { cp.type = -1; out.unknownIds.push_back(id); } else cp.type = it->second;
                haveId = true;
            } else if (k == "vertices") {
                cp.off = (unsigned)out.pts.size();
                expect('[');
                if (!peek(']')) for (;;) { out.pts.push_back(point()); if (peek(',')) { p++; continue; } break; }
                expect(']');
                cp.cnt = (unsigned)out.pts.size() - cp.off; haveV = true;
            } else if (k == "center") {
                cp.off = (unsigned)out.pts.size(); out.pts.push_back(point()); cp.cnt = 1; haveC = true; cp.isCircle = true;
            } else skipValue();
            if (peek(',')) { p++; continue; }
            expect('}'); break;
        }
        if (!haveSet || !haveId) fail("placement missing set_id or piece_id");
        if (haveV == haveC) fail("placement must have exactly one of vertices/center");
        out.pl.push_back(cp);
    }
    CompactLayout run() {
        expect('{');
        bool found = false;
        if (!peek('}')) for (;;) {
            std::string k = str(); expect(':');
            if (k == "placements") {
                if (found) fail("duplicate placements");
                found = true; expect('[');
                if (!peek(']')) for (;;) { placement(); if (peek(',')) { p++; continue; } break; }
                expect(']');
            } else skipValue();
            if (peek(',')) { p++; continue; }
            break;
        }
        expect('}');
        ws();
        if (p != e) fail("trailing data");
        if (!found) fail("missing placements");
        return std::move(out);
    }
};

// ---------------------------------------------------------------- geometry
inline double cross(Pt o, Pt a, Pt b) { return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x); }

inline double ptSegDist2(Pt p, Pt a, Pt b) {
    double dx = b.x - a.x, dy = b.y - a.y;
    double L2 = dx * dx + dy * dy;
    double t = L2 > 0 ? ((p.x - a.x) * dx + (p.y - a.y) * dy) / L2 : 0;
    t = std::max(0.0, std::min(1.0, t));
    double qx = a.x + t * dx - p.x, qy = a.y + t * dy - p.y;
    return qx * qx + qy * qy;
}

inline bool segIntersect(Pt a, Pt b, Pt c, Pt d) {
    double d1 = cross(c, d, a), d2 = cross(c, d, b), d3 = cross(a, b, c), d4 = cross(a, b, d);
    if (((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0))) return true;
    return false; // collinear/touching cases give distance 0 through ptSegDist anyway
}

inline double segSegDist2(Pt a, Pt b, Pt c, Pt d) {
    if (segIntersect(a, b, c, d)) return 0;
    return std::min(std::min(ptSegDist2(a, c, d), ptSegDist2(b, c, d)), std::min(ptSegDist2(c, a, b), ptSegDist2(d, a, b)));
}

inline bool pointInPoly(Pt q, const Pt* v, unsigned n) {
    bool in = false;
    for (unsigned i = 0, j = n - 1; i < n; j = i++) {
        if ((v[i].y > q.y) != (v[j].y > q.y)) {
            double x = v[j].x + (q.y - v[j].y) * (v[i].x - v[j].x) / (v[i].y - v[j].y);
            if (q.x < x) in = !in;
        }
    }
    return in;
}

struct Box { double x0, y0, x1, y1; };

struct Shape {          // fitted geometry of one placement
    bool circle = false;
    Pt c{0, 0}; double r = 0;
    unsigned off = 0, cnt = 0;   // into fitted pts
    Box bb{0, 0, 0, 0};
};

struct ValidationResult {
    bool parsed = false;
    bool valid = false;
    long long n = 0;              // official n if fully valid, else 0
    long long nSalvage = 0;       // sets with no violation at all (informational / salvage)
    double WA = 0, util = 0;
    long long numPlacements = 0;
    std::vector<std::string> errors;
    long long numErrors = 0;
    std::vector<long long> badSets;   // set_ids involved in any violation
    double seconds = 0;
    double minClearance = 1e300;      // smallest measured pair distance (diagnostic)
};

class Validator {
public:
    const Instance& in;
    explicit Validator(const Instance& inst) : in(inst) {}

    ValidationResult validateText(const std::string& text, size_t maxErr = 25) {
        ValidationResult R;
        CompactLayout lay;
        try { LayoutParser lp(text, in); lay = lp.run(); }
        catch (const std::exception& ex) { R.errors.push_back(ex.what()); R.numErrors = 1; R.WA = in.L * in.W; return R; }
        R.parsed = true;
        return validate(lay, maxErr, R);
    }

    ValidationResult validate(const CompactLayout& lay, size_t maxErr, ValidationResult R) {
        const size_t N = lay.pl.size();
        R.numPlacements = (long long)N;
        std::vector<char> bad(N, 0);
        auto err = [&](const std::string& m) { R.numErrors++; if (R.errors.size() < maxErr) R.errors.push_back(m); };
        std::vector<Shape> sh(N);
        std::vector<Pt> fp; fp.reserve(lay.pts.size());
        const double L = in.L, W = in.W;
        for (size_t i = 0; i < N; i++) {
            const CompactPlacement& c = lay.pl[i];
            if (!c.setIdOk) { bad[i] = 1; err("placement " + std::to_string(i) + ": set_id not a non-negative integer"); }
            if (c.type < 0) { bad[i] = 1; err("placement " + std::to_string(i) + ": unknown piece_id"); continue; }
            const PieceType& t = in.types[c.type];
            Shape& s = sh[i];
            bool finite = true;
            for (unsigned k = 0; k < c.cnt; k++) if (!std::isfinite(lay.pts[c.off + k].x) || !std::isfinite(lay.pts[c.off + k].y)) finite = false;
            if (!finite) { bad[i] = 1; err("placement " + std::to_string(i) + ": non-finite coordinate"); continue; }
            if (t.circle) {
                if (!c.isCircle) { bad[i] = 1; err("placement " + std::to_string(i) + ": circle piece given vertices"); continue; }
                s.circle = true; s.c = lay.pts[c.off]; s.r = t.r;
                s.bb = {s.c.x - s.r, s.c.y - s.r, s.c.x + s.r, s.c.y + s.r};
            } else {
                if (c.isCircle) { bad[i] = 1; err("placement " + std::to_string(i) + ": polygon piece given center"); continue; }
                if (c.cnt != t.v.size()) { bad[i] = 1; err("placement " + std::to_string(i) + " (" + t.id + "): vertex count " + std::to_string(c.cnt) + " != " + std::to_string(t.v.size())); continue; }
                // best-fit rigid transform
                unsigned m = c.cnt;
                double pmx = 0, pmy = 0, qmx = 0, qmy = 0;
                for (unsigned k = 0; k < m; k++) { pmx += t.v[k].x; pmy += t.v[k].y; qmx += lay.pts[c.off + k].x; qmy += lay.pts[c.off + k].y; }
                pmx /= m; pmy /= m; qmx /= m; qmy /= m;
                double sr = 0, si = 0;   // sum conj(p') * q'
                for (unsigned k = 0; k < m; k++) {
                    double px = t.v[k].x - pmx, py = t.v[k].y - pmy;
                    double qx = lay.pts[c.off + k].x - qmx, qy = lay.pts[c.off + k].y - qmy;
                    sr += px * qx + py * qy; si += px * qy - py * qx;
                }
                double th = std::atan2(si, sr), cs = std::cos(th), sn = std::sin(th);
                double maxDev = 0;
                s.off = (unsigned)fp.size(); s.cnt = m;
                Box bb{1e300, 1e300, -1e300, -1e300};
                for (unsigned k = 0; k < m; k++) {
                    double px = t.v[k].x - pmx, py = t.v[k].y - pmy;
                    Pt f{qmx + cs * px - sn * py, qmy + sn * px + cs * py};
                    double dx = f.x - lay.pts[c.off + k].x, dy = f.y - lay.pts[c.off + k].y;
                    maxDev = std::max(maxDev, std::sqrt(dx * dx + dy * dy));
                    fp.push_back(f);
                    bb.x0 = std::min(bb.x0, f.x); bb.y0 = std::min(bb.y0, f.y); bb.x1 = std::max(bb.x1, f.x); bb.y1 = std::max(bb.y1, f.y);
                }
                s.bb = bb;
                if (!(maxDev <= EPS) || !std::isfinite(bb.x0) || !std::isfinite(bb.x1) ||
                    !std::isfinite(bb.y0) || !std::isfinite(bb.y1)) {
                    bad[i] = 1;
                    char b[160]; std::snprintf(b, sizeof b, "placement %zu (%s): not a rigid copy (max deviation %.3g mm)", i, t.id.c_str(), maxDev);
                    err(b); continue;
                }
            }
            if (s.bb.x0 < -EPS || s.bb.y0 < -EPS || s.bb.x1 > L + EPS || s.bb.y1 > W + EPS) {
                bad[i] = 1;
                char b[200]; std::snprintf(b, sizeof b, "placement %zu (%s): outside fabric bbox [%.6f,%.6f]-[%.6f,%.6f]", i, t.id.c_str(), s.bb.x0, s.bb.y0, s.bb.x1, s.bb.y1);
                err(b);
            }
        }
        // ------------------------------------------------ pairwise clearance via uniform grid
        std::vector<size_t> ok;
        for (size_t i = 0; i < N; i++) if (!bad[i]) ok.push_back(i);
        if (!ok.empty()) {
            std::vector<double> ext;
            for (size_t i : ok) ext.push_back(std::max(sh[i].bb.x1 - sh[i].bb.x0, sh[i].bb.y1 - sh[i].bb.y0));
            std::nth_element(ext.begin(), ext.begin() + ext.size() / 2, ext.end());
            double cell = std::max(2.0, ext[ext.size() / 2] + GAP);
            double gx0 = -10, gy0 = -10;
            double spanX = 0, spanY = 0;
            for (size_t i : ok) { spanX = std::max(spanX, sh[i].bb.x1 + 10); spanY = std::max(spanY, sh[i].bb.y1 + 10); }
            for (size_t i : ok) { gx0 = std::min(gx0, sh[i].bb.x0 - 10); gy0 = std::min(gy0, sh[i].bb.y0 - 10); }
            long long nx = (long long)std::ceil((spanX - gx0) / cell) + 1, ny = (long long)std::ceil((spanY - gy0) / cell) + 1;
            while (nx * ny > 40000000LL) { cell *= 2; nx = (long long)std::ceil((spanX - gx0) / cell) + 1; ny = (long long)std::ceil((spanY - gy0) / cell) + 1; }
            std::vector<std::vector<unsigned>> grid((size_t)(nx * ny));
            const double h = GAP / 2;
            auto cx = [&](double x) { return std::max(0LL, std::min(nx - 1, (long long)std::floor((x - gx0) / cell))); };
            auto cy = [&](double y) { return std::max(0LL, std::min(ny - 1, (long long)std::floor((y - gy0) / cell))); };
            for (size_t i : ok) {
                const Box& b = sh[i].bb;
                for (long long yy = cy(b.y0 - h); yy <= cy(b.y1 + h); yy++)
                    for (long long xx = cx(b.x0 - h); xx <= cx(b.x1 + h); xx++) grid[(size_t)(yy * nx + xx)].push_back((unsigned)i);
            }
            const double need = GAP - EPS, need2 = need * need;
            for (long long yy = 0; yy < ny; yy++)
                for (long long xx = 0; xx < nx; xx++) {
                    const auto& cellv = grid[(size_t)(yy * nx + xx)];
                    for (size_t a = 0; a < cellv.size(); a++)
                        for (size_t b2 = a + 1; b2 < cellv.size(); b2++) {
                            unsigned i = cellv[a], j = cellv[b2];
                            const Box& A = sh[i].bb; const Box& B = sh[j].bb;
                            double ix0 = std::max(A.x0, B.x0) - h, iy0 = std::max(A.y0, B.y0) - h;
                            double ix1 = std::min(A.x1, B.x1) + h, iy1 = std::min(A.y1, B.y1) + h;
                            if (ix0 > ix1 || iy0 > iy1) continue;          // bboxes farther than gap
                            if (cx(ix0) != xx || cy(iy0) != yy) continue;  // dedupe: handled in owning cell
                            double d2 = pairDist2(sh[i], sh[j], fp, need);
                            if (d2 < 1e300) R.minClearance = std::min(R.minClearance, std::sqrt(d2));
                            if (d2 < need2) {
                                bad[i] = bad[j] = 1;
                                char bf[220];
                                std::snprintf(bf, sizeof bf, "clearance violation: placement %u (%s) and %u (%s): distance %.9f < 1",
                                              i, in.types[lay.pl[i].type].id.c_str(), j, in.types[lay.pl[j].type].id.c_str(), std::sqrt(d2));
                                err(bf);
                            }
                        }
                }
        }
        // ------------------------------------------------ complete-set accounting
        std::map<long long, std::vector<int>> sets;
        std::map<long long, bool> setBad;
        for (size_t i = 0; i < N; i++) {
            const auto& c = lay.pl[i];
            if (!c.setIdOk) continue;
            auto& v = sets[c.setId];
            if (v.empty()) v.assign(in.types.size(), 0);
            if (c.type >= 0) v[c.type]++;
            else setBad[c.setId] = true;
            if (bad[i]) setBad[c.setId] = true;
        }
        long long good = 0;
        for (auto& kv : sets) {
            bool complete = true;
            for (size_t t = 0; t < in.types.size(); t++) if (kv.second[t] != in.types[t].qty) complete = false;
            if (!complete) { err("set " + std::to_string(kv.first) + ": incomplete or wrong quantities"); setBad[kv.first] = true; }
            if (setBad[kv.first]) R.badSets.push_back(kv.first); else good++;
        }
        R.nSalvage = good;
        R.valid = (R.numErrors == 0);
        R.n = R.valid ? (long long)sets.size() : 0;
        R.WA = in.L * in.W - R.n * in.setArea;
        R.util = R.n * in.setArea / (in.L * in.W);
        return R;
    }

private:
    // squared distance (early-outs once >= need^2 is certain is NOT used: we want exact min when close)
    double pairDist2(const Shape& a, const Shape& b, const std::vector<Pt>& fp, double need) const {
        if (a.circle && b.circle) {
            double d = std::hypot(a.c.x - b.c.x, a.c.y - b.c.y) - a.r - b.r;
            return d <= 0 ? 0 : d * d;
        }
        if (a.circle || b.circle) {
            const Shape& c = a.circle ? a : b; const Shape& p = a.circle ? b : a;
            const Pt* v = &fp[p.off];
            if (pointInPoly(c.c, v, p.cnt)) return 0;
            double m2 = 1e300;
            double lim = c.r + need + 1;
            for (unsigned i = 0, j = p.cnt - 1; i < p.cnt; j = i++) {
                Pt s0 = v[j], s1 = v[i];
                if (std::min(s0.x, s1.x) > c.c.x + lim || std::max(s0.x, s1.x) < c.c.x - lim ||
                    std::min(s0.y, s1.y) > c.c.y + lim || std::max(s0.y, s1.y) < c.c.y - lim) continue;
                m2 = std::min(m2, ptSegDist2(c.c, s0, s1));
            }
            if (m2 >= 1e300) return 1e300;
            double d = std::sqrt(m2) - c.r;
            return d <= 0 ? 0 : d * d;
        }
        const Pt* va = &fp[a.off]; const Pt* vb = &fp[b.off];
        // containment (no boundary crossing but one inside the other)
        if (pointInPoly(va[0], vb, b.cnt) || pointInPoly(vb[0], va, a.cnt)) return 0;
        const double g = need + 1;
        Box ea{b.bb.x0 - g, b.bb.y0 - g, b.bb.x1 + g, b.bb.y1 + g};
        Box eb{a.bb.x0 - g, a.bb.y0 - g, a.bb.x1 + g, a.bb.y1 + g};
        std::vector<unsigned> sa, sb;
        for (unsigned i = 0, j = a.cnt - 1; i < a.cnt; j = i++) {
            Pt s0 = va[j], s1 = va[i];
            if (std::max(s0.x, s1.x) < ea.x0 || std::min(s0.x, s1.x) > ea.x1 || std::max(s0.y, s1.y) < ea.y0 || std::min(s0.y, s1.y) > ea.y1) continue;
            sa.push_back(j);
        }
        for (unsigned i = 0, j = b.cnt - 1; i < b.cnt; j = i++) {
            Pt s0 = vb[j], s1 = vb[i];
            if (std::max(s0.x, s1.x) < eb.x0 || std::min(s0.x, s1.x) > eb.x1 || std::max(s0.y, s1.y) < eb.y0 || std::min(s0.y, s1.y) > eb.y1) continue;
            sb.push_back(j);
        }
        double m2 = 1e300;
        for (unsigned j : sa) {
            Pt a0 = va[j], a1 = va[(j + 1) % a.cnt];
            double ax0 = std::min(a0.x, a1.x) - g, ax1 = std::max(a0.x, a1.x) + g, ay0 = std::min(a0.y, a1.y) - g, ay1 = std::max(a0.y, a1.y) + g;
            for (unsigned k : sb) {
                Pt b0 = vb[k], b1 = vb[(k + 1) % b.cnt];
                if (std::max(b0.x, b1.x) < ax0 || std::min(b0.x, b1.x) > ax1 || std::max(b0.y, b1.y) < ay0 || std::min(b0.y, b1.y) > ay1) continue;
                m2 = std::min(m2, segSegDist2(a0, a1, b0, b1));
                if (m2 == 0) return 0;
            }
        }
        return m2;
    }
};

inline std::string resultToJson(const ValidationResult& r) {
    std::string s = "{";
    char b[256];
    std::snprintf(b, sizeof b, "\"valid\": %s, \"n\": %lld, \"n_salvageable\": %lld, \"WA\": %.4f, \"utilization\": %.6f, \"placements\": %lld, \"num_errors\": %lld, \"min_clearance\": %.9f, \"seconds\": %.3f, \"errors\": [",
                  r.valid ? "true" : "false", r.n, r.nSalvage, r.WA, r.util, r.numPlacements, r.numErrors, r.minClearance >= 1e300 ? -1.0 : r.minClearance, r.seconds);
    s += b;
    for (size_t i = 0; i < r.errors.size(); i++) {
        std::string e;
        for (char c : r.errors[i]) { if (c == '"' || c == '\\') e += '\\'; e += c; }
        s += (i ? ", \"" : "\"") + e + "\"";
    }
    s += "]}";
    return s;
}

} // namespace nestra
