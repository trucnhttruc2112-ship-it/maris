// HKT Nesting – bộ giải xếp mảnh vải (IT Hackathon 2026)
//
//   ./nest input.json [output.json] [--time 100] [--cell 1] [--ystep 1] [--angles 8] [--patience 6] [--pairs 1] [--seed 12345] [-q]
//
// Đọc đầu vào JSON { L, W, pieces[] }, in ra { placements[] }.
// Thuật toán: raster bảo toàn trên lưới + bottom-left fill + ghép cặp mảnh cùng loại
//             + danh mục chiến lược,
// xem README.md. Không dùng mạng, không đọc tên tệp.

#include "json.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

using json = nlohmann::json;
using Clock = std::chrono::steady_clock;

static const double GAP = 1.0;      // khoảng cách tối thiểu giữa hai mảnh (mm)
static const double DELTA = 0.02;   // nới thêm cho chắc khi raster

struct Pt { double x, y; };

// ---------------------------------------------------------------- hình học

static double signedArea(const std::vector<Pt>& v) {
    double s = 0;
    for (size_t i = 0, j = v.size() - 1; i < v.size(); j = i++)
        s += v[j].x * v[i].y - v[i].x * v[j].y;
    return s / 2;
}
static std::vector<Pt> rotatePts(const std::vector<Pt>& v, double a) {
    double c = std::cos(a), s = std::sin(a);
    std::vector<Pt> o(v.size());
    for (size_t i = 0; i < v.size(); i++) o[i] = { v[i].x * c - v[i].y * s, v[i].x * s + v[i].y * c };
    return o;
}
struct Box { double x0, y0, x1, y1; };
static Box bbox(const std::vector<Pt>& v) {
    Box b{ 1e300, 1e300, -1e300, -1e300 };
    for (const Pt& p : v) {
        b.x0 = std::min(b.x0, p.x); b.y0 = std::min(b.y0, p.y);
        b.x1 = std::max(b.x1, p.x); b.y1 = std::max(b.y1, p.y);
    }
    return b;
}
static std::vector<Pt> hull(std::vector<Pt> p) {
    std::sort(p.begin(), p.end(), [](const Pt& a, const Pt& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); });
    auto cr = [](const Pt& o, const Pt& a, const Pt& b) { return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x); };
    std::vector<Pt> lo, up;
    for (const Pt& q : p) { while (lo.size() >= 2 && cr(lo[lo.size() - 2], lo.back(), q) <= 0) lo.pop_back(); lo.push_back(q); }
    for (size_t i = p.size(); i-- > 0;) { const Pt& q = p[i]; while (up.size() >= 2 && cr(up[up.size() - 2], up.back(), q) <= 0) up.pop_back(); up.push_back(q); }
    lo.pop_back(); up.pop_back();
    lo.insert(lo.end(), up.begin(), up.end());
    return lo;
}
// 0/90/180/270° và 4 góc làm hộp bao nhỏ nhất nằm ngang
static std::vector<double> candidateAngles(const std::vector<Pt>& v, int want) {
    std::vector<Pt> h = hull(v);
    double best = 0, bestA = 1e300;
    for (size_t i = 0; i < h.size(); i++) {
        const Pt& a = h[i]; const Pt& b = h[(i + 1) % h.size()];
        double ang = -std::atan2(b.y - a.y, b.x - a.x);
        Box bb = bbox(rotatePts(h, ang));
        double ar = (bb.x1 - bb.x0) * (bb.y1 - bb.y0);
        if (ar < bestA - 1e-9) { bestA = ar; best = ang; }
    }
    std::vector<double> out;
    auto add = [&](double a) {
        a = std::fmod(std::fmod(a, 2 * M_PI) + 2 * M_PI, 2 * M_PI);
        for (double b : out) if (std::fabs(b - a) < 1e-6 || std::fabs(std::fabs(b - a) - 2 * M_PI) < 1e-6) return;
        out.push_back(a);
    };
    for (int k = 0; k < 4; k++) add(k * M_PI / 2);
    for (int k = 0; k < 4; k++) add(best + k * M_PI / 2);
    for (int k = 1; k < 8 && (int)out.size() < want; k += 2) add(k * M_PI / 4);
    for (int k = 1; k < 8 && (int)out.size() < want; k += 2) add(best + k * M_PI / 4);
    return out;
}

// ------------------------------------------- raster bảo toàn (mảnh ⊕ ô vuông)

struct Span { int a, b; };            // khoảng ô [a, b)
struct MaskRow { int dy; std::vector<Span> s; };
struct Mask { std::vector<MaskRow> rows; double w = 0, h = 0; };

static Mask rasterize(const std::vector<Pt>& v, double cx, double cy, double r) {
    Mask m;
    Box bb = bbox(v);
    m.w = bb.x1 - bb.x0; m.h = bb.y1 - bb.y0;
    const size_t n = v.size();
    int j0 = (int)std::floor(-r / cy), j1 = (int)std::ceil((m.h + r) / cy) - 1;
    std::vector<std::pair<double, double>> iv;
    std::vector<double> xs;
    for (int j = j0; j <= j1; j++) {
        double ylo = j * cy - r, yhi = (j + 1) * cy + r;
        iv.clear();
        for (size_t i = 0, k = n - 1; i < n; k = i++) {
            double px = v[k].x, py = v[k].y, qx = v[i].x, qy = v[i].y;
            if (std::max(py, qy) < ylo || std::min(py, qy) > yhi) continue;
            double xa, xb;
            if (std::fabs(qy - py) < 1e-12) { xa = std::min(px, qx); xb = std::max(px, qx); }
            else {
                double t0 = (ylo - py) / (qy - py), t1 = (yhi - py) / (qy - py);
                if (t0 > t1) std::swap(t0, t1);
                t0 = std::max(0.0, t0); t1 = std::min(1.0, t1);
                double x0 = px + (qx - px) * t0, x1 = px + (qx - px) * t1;
                xa = std::min(x0, x1); xb = std::max(x0, x1);
            }
            iv.push_back({ xa, xb });
        }
        // một đường quét bên trong dải, để lấy phần ruột của đa giác
        double ym = (std::max(ylo, 0.0) + std::min(yhi, m.h)) / 2 + 1.234567e-7;
        if (ym > 0 && ym < m.h) {
            xs.clear();
            for (size_t i = 0, k = n - 1; i < n; k = i++) {
                double px = v[k].x, py = v[k].y, qx = v[i].x, qy = v[i].y;
                if ((py <= ym) != (qy <= ym)) xs.push_back(px + (ym - py) / (qy - py) * (qx - px));
            }
            std::sort(xs.begin(), xs.end());
            for (size_t i = 0; i + 1 < xs.size(); i += 2) iv.push_back({ xs[i], xs[i + 1] });
        }
        if (iv.empty()) continue;
        std::vector<Span> cells;
        cells.reserve(iv.size());
        for (auto& p : iv) cells.push_back({ (int)std::floor((p.first - r) / cx), (int)std::ceil((p.second + r) / cx) });
        std::sort(cells.begin(), cells.end(), [](const Span& a, const Span& b) { return a.a < b.a; });
        MaskRow row; row.dy = j;
        row.s.push_back(cells[0]);
        for (size_t i = 1; i < cells.size(); i++) {
            Span& L = row.s.back();
            if (cells[i].a <= L.b) { if (cells[i].b > L.b) L.b = cells[i].b; }
            else row.s.push_back(cells[i]);
        }
        m.rows.push_back(std::move(row));
    }
    return m;
}

// ------------------------------------------------- lưới chiếm chỗ (theo hàng)

struct Grid {
    std::vector<std::vector<Span>> rows;
    explicit Grid(int n) : rows(n) {}
    void clear() { for (auto& r : rows) r.clear(); }
    static size_t lb(const std::vector<Span>& row, int s) {
        size_t lo = 0, hi = row.size();
        while (lo < hi) { size_t m = (lo + hi) / 2; if (row[m].b > s) hi = m; else lo = m + 1; }
        return lo;
    }
    // x nhỏ nhất ≥ x0 không va chạm, hoặc -1 nếu vượt xmax
    int findX(const Mask& mask, int oy, int x0, int xmax) const {
        int x = x0; const int nr = (int)rows.size();
        bool moved = true;
        while (moved) {
            moved = false;
            for (const MaskRow& mr : mask.rows) {
                int y = oy + mr.dy;
                if (y < 0 || y >= nr) continue;
                const std::vector<Span>& row = rows[y];
                if (row.empty()) continue;
                for (const Span& sp : mr.s) {
                    for (;;) {
                        int s = sp.a + x, e = sp.b + x;
                        size_t i = lb(row, s);
                        if (i < row.size() && row[i].a < e) { x = row[i].b - sp.a; moved = true; if (x > xmax) return -1; }
                        else break;
                    }
                }
            }
        }
        return x;
    }
    void insert(const Mask& mask, int ox, int oy) {
        const int nr = (int)rows.size();
        for (const MaskRow& mr : mask.rows) {
            int y = oy + mr.dy;
            if (y < 0 || y >= nr) continue;
            std::vector<Span>& row = rows[y];
            for (const Span& sp : mr.s) {
                int s = sp.a + ox, e = sp.b + ox;
                size_t i = lb(row, s - 1), j = i;
                while (j < row.size() && row[j].a <= e) { s = std::min(s, row[j].a); e = std::max(e, row[j].b); j++; }
                row.erase(row.begin() + i, row.begin() + j);
                row.insert(row.begin() + i, Span{ s, e });
            }
        }
    }
};

// ------------------------------------------------- ghép cặp hai mảnh cùng loại

static int rowIndex(const Mask& m, int dy) {
    int lo = 0, hi = (int)m.rows.size();
    while (lo < hi) { int mid = (lo + hi) / 2; if (m.rows[mid].dy < dy) lo = mid + 1; else hi = mid; }
    return (lo < (int)m.rows.size() && m.rows[lo].dy == dy) ? lo : -1;
}
// dịch ngang nhỏ nhất ≥ 0 để B (lệch dọc dy ô) không chạm A
static int minDx(const Mask& A, const Mask& B, int dy, int xmax) {
    int x = 0; bool moved = true;
    while (moved) {
        moved = false;
        for (const MaskRow& rb : B.rows) {
            int ri = rowIndex(A, rb.dy + dy);
            if (ri < 0) continue;
            const std::vector<Span>& ra = A.rows[ri].s;
            for (const Span& sb : rb.s) {
                for (;;) {
                    int s = sb.a + x, e = sb.b + x;
                    bool hit = false;
                    for (const Span& sa : ra) if (sa.a < e && sa.b > s) { x = sa.b - sb.a; moved = hit = true; break; }
                    if (!hit) break;
                    if (x > xmax) return -1;
                }
            }
        }
    }
    return x;
}
static Mask unionMask(const Mask& A, int axd, int ayd, const Mask& B, int bxd, int byd) {
    std::vector<MaskRow> all;
    auto push = [&](const Mask& M, int xd, int yd) {
        for (const MaskRow& r : M.rows) {
            MaskRow q; q.dy = r.dy + yd;
            for (const Span& sp : r.s) q.s.push_back({ sp.a + xd, sp.b + xd });
            all.push_back(std::move(q));
        }
    };
    push(A, axd, ayd); push(B, bxd, byd);
    std::sort(all.begin(), all.end(), [](const MaskRow& a, const MaskRow& b) { return a.dy < b.dy; });
    Mask m;
    for (size_t i = 0; i < all.size();) {
        size_t j = i; std::vector<Span> sp;
        while (j < all.size() && all[j].dy == all[i].dy) { for (const Span& x : all[j].s) sp.push_back(x); j++; }
        std::sort(sp.begin(), sp.end(), [](const Span& a, const Span& b) { return a.a < b.a; });
        MaskRow row; row.dy = all[i].dy; row.s.push_back(sp[0]);
        for (size_t k = 1; k < sp.size(); k++) {
            Span& L = row.s.back();
            if (sp[k].a <= L.b) { if (sp[k].b > L.b) L.b = sp[k].b; }
            else row.s.push_back(sp[k]);
        }
        m.rows.push_back(std::move(row));
        i = j;
    }
    return m;
}

// ------------------------------------------------------------------ dữ liệu

struct Piece {
    std::string id;
    int quantity = 1;
    bool circle = false;
    double radius = 0;
    std::vector<Pt> vertices;
    double area = 0;
};
struct Variant { double ang; std::vector<Pt> nv; Mask mask; bool circle = false;
                 int cnt = 1;                       // số mảnh trong biến thể (1 hoặc 2)
                 int va = -1, vb = -1;              // với cặp: hai biến thể đơn hợp thành
                 int adx = 0, ady = 0, bdx = 0, bdy = 0; };
struct Prep { int t; std::vector<Variant> variants; std::vector<Variant> pairs; double area; };
struct Placed { int t; int vi; int ox, oy; bool isPair = false; };

struct Opt {
    double cellX = 1, cellY = 1;
    int ystep = 1;
    double timeLimit = 100;
    uint32_t seed = 12345;
    int angles = 8;
    std::vector<double> kys{ 0.7, 1.5, 0.3 };
    int patience = 6;   // số vòng liên tiếp không tiến bộ thì dừng
    double pairFrac = 1;// tỉ lệ ghép hai mảnh cùng loại thành một cụm
    bool quiet = false;
};

struct Inst {
    double L = 6000, W = 1500;
    std::vector<Piece> pieces;
};

static uint32_t rngState;
static double rnd01() {
    rngState += 0x6D2B79F5u;
    uint32_t t = rngState;
    t = (t ^ (t >> 15)) * (1u | t);
    t ^= t + (t ^ (t >> 7)) * (61u | t);
    return (double)((t ^ (t >> 14))) / 4294967296.0;
}

// ---------------------------------------------------------------- bộ giải

// dựng tối đa 3 cụm hai mảnh cùng loại, chọn theo hộp bao nhỏ nhất
static void buildPairs(Prep& pp, const Opt& o, double L, double W) {
    const size_t n = pp.variants.size();
    const int xmax = (int)std::ceil(L / o.cellX);
    struct Cand { double score; int i, j, dy; };
    std::vector<Cand> best;
    auto consider = [&](int i, int j, int dy, std::vector<Cand>& into) {
        const Mask& A = pp.variants[i].mask; const Mask& B = pp.variants[j].mask;
        int dx = minDx(A, B, dy, xmax);
        if (dx < 0) return;
        int ady = std::max(0, -dy), bdy = dy + ady;
        double w = std::max(A.w, dx * o.cellX + B.w);
        double h = std::max(ady * o.cellY + A.h, bdy * o.cellY + B.h);
        if (w > L + 1e-9 || h > W + 1e-9) return;
        into.push_back({ w * h, i, j, dy });
    };
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double d = std::fmod(std::fabs(pp.variants[j].ang - pp.variants[i].ang), 2 * M_PI);
            if (!(d < 1e-6 || std::fabs(d - M_PI) < 1e-6 || std::fabs(d - 2 * M_PI) < 1e-6)) continue;
            const Mask& A = pp.variants[i].mask; const Mask& B = pp.variants[j].mask;
            int lo = -(int)std::ceil(B.h / o.cellY) - 2, hi = (int)std::ceil(A.h / o.cellY) + 2;
            if (i == j) lo = 0;                       // đối xứng, chỉ cần một nửa
            int range = hi - lo, step = std::max(1, range / 150);
            std::vector<Cand> coarse;
            for (int dy = lo; dy <= hi; dy += step) consider((int)i, (int)j, dy, coarse);
            std::sort(coarse.begin(), coarse.end(), [](const Cand& a, const Cand& b) { return a.score < b.score; });
            if (coarse.size() > 6) coarse.resize(6);
            std::vector<Cand> fine = coarse;
            if (step > 1)
                for (const Cand& c : coarse)
                    for (int dy = std::max(lo, c.dy - step); dy <= std::min(hi, c.dy + step); dy++)
                        consider((int)i, (int)j, dy, fine);
            for (const Cand& c : fine) best.push_back(c);
        }
    }
    std::sort(best.begin(), best.end(), [](const Cand& a, const Cand& b) { return a.score < b.score; });
    for (const Cand& c : best) {
        if (pp.pairs.size() >= 3) break;
        bool dup = false;
        for (const Variant& v : pp.pairs) if (std::fabs(v.mask.w * v.mask.h - c.score) < 1e-6) dup = true;
        if (dup) continue;
        const Mask& A = pp.variants[c.i].mask; const Mask& B = pp.variants[c.j].mask;
        int dx = minDx(A, B, c.dy, xmax);
        if (dx < 0) continue;
        int ady = std::max(0, -c.dy), bdy = c.dy + ady;
        Variant v;
        v.ang = 0; v.cnt = 2; v.va = c.i; v.vb = c.j;
        v.adx = 0; v.ady = ady; v.bdx = dx; v.bdy = bdy;
        v.mask = unionMask(A, 0, ady, B, dx, bdy);
        v.mask.w = std::max(A.w, dx * o.cellX + B.w);
        v.mask.h = std::max(ady * o.cellY + A.h, bdy * o.cellY + B.h);
        pp.pairs.push_back(std::move(v));
    }
}

static std::vector<Prep> prepare(const Inst& in, const Opt& o) {
    double r = GAP / 2 + DELTA;
    std::vector<Prep> prep;
    for (size_t t = 0; t < in.pieces.size(); t++) {
        const Piece& p = in.pieces[t];
        Prep pp; pp.t = (int)t; pp.area = p.area;
        if (p.circle) {
            const int k = 64;
            double R = p.radius, Rc = R / std::cos(M_PI / k);
            std::vector<Pt> poly(k);
            for (int i = 0; i < k; i++) poly[i] = { R + Rc * std::cos(2 * M_PI * i / k), R + Rc * std::sin(2 * M_PI * i / k) };
            Variant v; v.ang = 0; v.circle = true; v.mask = rasterize(poly, o.cellX, o.cellY, r);
            v.mask.w = 2 * R; v.mask.h = 2 * R;
            pp.variants.push_back(std::move(v));
        } else {
            for (double a : candidateAngles(p.vertices, o.angles)) {
                std::vector<Pt> rv = rotatePts(p.vertices, a);
                Box bb = bbox(rv);
                if (bb.x1 - bb.x0 > in.L + 1e-9 || bb.y1 - bb.y0 > in.W + 1e-9) continue;
                Variant v; v.ang = a;
                v.nv.resize(rv.size());
                for (size_t i = 0; i < rv.size(); i++) v.nv[i] = { rv[i].x - bb.x0, rv[i].y - bb.y0 };
                v.mask = rasterize(v.nv, o.cellX, o.cellY, r);
                pp.variants.push_back(std::move(v));
            }
        }
        prep.push_back(std::move(pp));
    }
    if (o.pairFrac > 0) for (Prep& pp : prep) buildPairs(pp, o, in.L, in.W);
    return prep;
}

static double sortKey(const Prep& pp, int key) {
    if (key == 1) { double m = 0; for (const Variant& v : pp.variants) m = std::max(m, std::max(v.mask.w, v.mask.h)); return m; }
    if (key == 2) { double m = 1e300; for (const Variant& v : pp.variants) m = std::min(m, v.mask.w * v.mask.h); return m; }
    return pp.area;
}
struct Item { int t; bool pair; };
static std::vector<Item> sortedItems(const std::vector<Prep>& prep, const std::vector<int>& counts, int key, double jitter, double pairFrac = 0) {
    std::vector<int> items;
    for (size_t t = 0; t < prep.size(); t++) for (int k = 0; k < counts[t]; k++) items.push_back((int)t);
    std::vector<double> sk(prep.size());
    for (size_t t = 0; t < prep.size(); t++) sk[t] = sortKey(prep[t], key);
    std::vector<double> w(items.size());
    for (size_t i = 0; i < items.size(); i++) w[i] = sk[items[i]] * (jitter > 0 ? 1 + jitter * (rnd01() - 0.5) : 1);
    std::vector<int> ord(items.size());
    for (size_t i = 0; i < ord.size(); i++) ord[i] = (int)i;
    std::sort(ord.begin(), ord.end(), [&](int a, int b) { return w[a] > w[b] || (w[a] == w[b] && items[a] < items[b]); });
    std::vector<Item> out;
    out.reserve(items.size());
    for (size_t i = 0; i < ord.size(); i++) out.push_back({ items[ord[i]], false });
    if (pairFrac > 0) {
        std::vector<int> pending(prep.size(), -1);
        std::vector<Item> merged;
        for (size_t i = 0; i < out.size(); i++) {
            int t = out[i].t;
            if (!prep[t].pairs.empty() && pending[t] >= 0 && rnd01() < pairFrac) {
                merged[pending[t]].pair = true;
                pending[t] = -1;
                continue;                         // hai mảnh gộp thành một cụm
            }
            if (!prep[t].pairs.empty()) pending[t] = (int)merged.size();
            merged.push_back(out[i]);
        }
        out.swap(merged);
    }
    return out;
}

struct Solver {
    const Inst& in; const Opt& o; const std::vector<Prep>& prep;
    Clock::time_point deadline;

    bool placeItems(Grid& g, const std::vector<Item>& items, std::vector<Placed>& out, double ky) const {
        const double cx = o.cellX, cy = o.cellY;
        int tick = 0;
        for (const Item& it : items) {
            const int t = it.t;
            if ((++tick & 15) == 0 && Clock::now() > deadline) return false;
            const Prep& pp = prep[t];
            const std::vector<Variant>& vars = it.pair ? pp.pairs : pp.variants;
            bool have = false; double bestScore = 0; int bOx = 0, bOy = 0, bVi = 0;
            for (size_t vi = 0; vi < vars.size(); vi++) {
                const Mask& m = vars[vi].mask;
                int maxOx = (int)std::floor((in.L - m.w) / cx + 1e-9);
                int maxOy = (int)std::floor((in.W - m.h) / cy + 1e-9);
                if (maxOx < 0 || maxOy < 0) continue;
                for (int oy = 0; oy <= maxOy; oy += o.ystep) {
                    int cap = have ? std::min(maxOx, (int)std::floor((bestScore - ky * oy * cy) / cx + 1e-9)) : maxOx;
                    if (cap < 0) continue;
                    int x = g.findX(m, oy, 0, cap);
                    if (x < 0) continue;
                    double score = x * cx + ky * oy * cy;
                    if (!have || score < bestScore - 1e-9) { have = true; bestScore = score; bOx = x; bOy = oy; bVi = (int)vi; }
                }
                if (maxOy % o.ystep) {
                    int oy = maxOy;
                    int cap = have ? std::min(maxOx, (int)std::floor((bestScore - ky * oy * cy) / cx + 1e-9)) : maxOx;
                    if (cap >= 0) {
                        int x = g.findX(m, oy, 0, cap);
                        if (x >= 0) {
                            double score = x * cx + ky * oy * cy;
                            if (!have || score < bestScore - 1e-9) { have = true; bestScore = score; bOx = x; bOy = oy; bVi = (int)vi; }
                        }
                    }
                }
            }
            if (!have) {
                if (!it.pair) continue;
                // cụm không vừa: xếp lại từng mảnh một
                std::vector<Item> single{ { t, false }, { t, false } };
                if (!placeItems(g, single, out, ky)) return false;
                continue;
            }
            g.insert(vars[bVi].mask, bOx, bOy);
            out.push_back({ t, bVi, bOx, bOy, it.pair });
        }
        return true;
    }

    int countSets(const std::vector<Placed>& placed) const {
        std::vector<int> cnt(prep.size(), 0);
        for (const Placed& p : placed) cnt[p.t] += p.isPair ? 2 : 1;
        int n = 1 << 30;
        for (size_t t = 0; t < prep.size(); t++) n = std::min(n, cnt[t] / in.pieces[prep[t].t].quantity);
        return n;
    }
    std::vector<Placed> trimTo(const std::vector<Placed>& placed, int target, std::vector<int>& used) const {
        used.assign(prep.size(), 0);
        std::vector<Placed> kept;
        for (const Placed& p : placed) {
            int q = in.pieces[prep[p.t].t].quantity, c = p.isPair ? 2 : 1;
            if (used[p.t] + c <= target * q) { used[p.t] += c; kept.push_back(p); }
        }
        return kept;
    }

    // xếp N bộ rồi sửa tăng dần: bỏ mảnh thừa, cố thêm một bộ nữa
    std::pair<int, std::vector<Placed>> attempt(int N, int key, double ky, double jitter, double pf) const {
        int Hc = (int)std::ceil(in.W / o.cellY);
        Grid g(Hc);
        std::vector<Placed> placed;
        std::vector<int> counts(prep.size());
        for (size_t t = 0; t < prep.size(); t++) counts[t] = in.pieces[prep[t].t].quantity * N;
        placeItems(g, sortedItems(prep, counts, key, jitter, pf), placed, ky);
        int n = countSets(placed);
        for (;;) {
            if (Clock::now() > deadline) break;
            int target = n + 1;
            std::vector<int> used;
            std::vector<Placed> kept = trimTo(placed, target, used);
            Grid g2(Hc);
            for (const Placed& p : kept) g2.insert((p.isPair ? prep[p.t].pairs : prep[p.t].variants)[p.vi].mask, p.ox, p.oy);
            std::vector<int> missing(prep.size());
            for (size_t t = 0; t < prep.size(); t++) missing[t] = target * in.pieces[prep[t].t].quantity - used[t];
            std::vector<Placed> np = kept;
            if (!placeItems(g2, sortedItems(prep, missing, key, jitter, pf), np, ky)) break;
            if (countSets(np) >= target) { placed = np; n = target; }
            else break;
        }
        std::vector<int> used;
        return { n, trimTo(placed, n, used) };
    }
};

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::vector<std::string> pos;
    Opt o;
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        if (a == "-q" || a == "--quiet") o.quiet = true;
        else if (a.rfind("--", 0) == 0 && i + 1 < argc) {
            std::string k = a.substr(2), v = argv[++i];
            if (k == "time") o.timeLimit = std::stod(v);
            else if (k == "cell") { o.cellX = o.cellY = std::stod(v); }
            else if (k == "cellX") o.cellX = std::stod(v);
            else if (k == "cellY") o.cellY = std::stod(v);
            else if (k == "ystep") o.ystep = std::stoi(v);
            else if (k == "angles") o.angles = std::stoi(v);
            else if (k == "kys") { o.kys.clear(); size_t p = 0; while (p < v.size()) { size_t c = v.find(',', p); o.kys.push_back(std::stod(v.substr(p, c - p))); if (c == std::string::npos) break; p = c + 1; } }
            else if (k == "patience") o.patience = std::stoi(v);
            else if (k == "seed") o.seed = (uint32_t)std::stoul(v);
            else if (k == "pairs") o.pairFrac = std::stod(v);
        } else pos.push_back(a);
    }
    if (pos.empty()) {
        std::cerr << "Dùng: nest input.json [output.json] [--time 100] [--cell 1] [--ystep 1] [--angles 8] [--patience 6] [--pairs 1] [--seed 12345] [-q]\n";
        return 1;
    }
    auto t0 = Clock::now();

    json j;
    { std::ifstream f(pos[0]); if (!f) { std::cerr << "Không mở được " << pos[0] << "\n"; return 1; } f >> j; }
    Inst in;
    in.L = j.value("L", 6000.0);
    in.W = j.value("W", 1500.0);
    for (const auto& p : j.at("pieces")) {
        Piece pc;
        pc.id = p.at("id").get<std::string>();
        pc.quantity = p.value("quantity", 1);
        if (p.contains("radius")) {
            pc.circle = true; pc.radius = p.at("radius").get<double>();
            pc.area = M_PI * pc.radius * pc.radius;
        } else {
            for (const auto& v : p.at("vertices")) pc.vertices.push_back({ v[0].get<double>(), v[1].get<double>() });
            pc.area = std::fabs(signedArea(pc.vertices));
        }
        in.pieces.push_back(std::move(pc));
    }

    rngState = o.seed;
    std::vector<Prep> prep = prepare(in, o);
    double Aset = 0;
    for (size_t t = 0; t < prep.size(); t++) Aset += prep[t].area * in.pieces[prep[t].t].quantity;
    int upper = (int)std::floor(in.L * in.W / Aset);

    Solver S{ in, o, prep, t0 + std::chrono::milliseconds((long long)(o.timeLimit * 1000)) };
    int bestN = 0, stale = 0;
    std::vector<Placed> bestP;
    int N = std::max(1, (int)std::floor(upper * 0.78));
    const std::vector<double>& kyList = o.kys;
    for (int round = 0; round < 4000 && Clock::now() < S.deadline; round++) {
        int key = round % 3;
        double ky = kyList[(round / 3) % kyList.size()];
        double jitter = round < 9 ? 0 : 0.08 + 0.3 * rnd01();
        if (round > 0) N = std::min(upper, bestN + 1 + ((round / 3) % 2));
        double pf = o.pairFrac;
        auto res = S.attempt(N, key, ky, jitter, pf);
        if (res.first > bestN) { bestN = res.first; bestP = res.second; stale = 0; } else stale++;
        if (!o.quiet)
            std::cerr << "vòng " << round + 1 << ": thử " << N << " → " << res.first
                      << ", tốt nhất " << bestN << "/" << upper << "  "
                      << std::chrono::duration<double>(Clock::now() - t0).count() << "s\n";
        if (bestN >= upper) break;
        if (o.patience > 0 && stale >= o.patience) {
            if (!o.quiet) std::cerr << "dừng sớm: " << stale << " vòng liên tiếp không tiến bộ\n";
            break;
        }
    }

    // ------------------------------------------------------------- kết quả
    json out;
    out["placements"] = json::array();
    std::vector<int> used(prep.size(), 0);
    std::vector<json> rows;
    auto emit = [&](int t, const Variant& v, double X, double Y) {
        const Piece& pc = in.pieces[prep[t].t];
        if (used[t] >= bestN * pc.quantity) return;
        int setId = used[t] / pc.quantity + 1;
        used[t]++;
        json e;
        e["set_id"] = setId;
        e["piece_id"] = pc.id;
        if (v.circle) e["center"] = json::array({ X + pc.radius, Y + pc.radius });
        else {
            json vs = json::array();
            for (const Pt& q : v.nv) vs.push_back(json::array({ q.x + X, q.y + Y }));
            e["vertices"] = vs;
        }
        rows.push_back(std::move(e));
    };
    for (const Placed& p : bestP) {
        const Prep& pp = prep[p.t];
        if (p.isPair) {
            const Variant& pv = pp.pairs[p.vi];
            emit(p.t, pp.variants[pv.va], (p.ox + pv.adx) * o.cellX, (p.oy + pv.ady) * o.cellY);
            emit(p.t, pp.variants[pv.vb], (p.ox + pv.bdx) * o.cellX, (p.oy + pv.bdy) * o.cellY);
        } else {
            emit(p.t, pp.variants[p.vi], p.ox * o.cellX, p.oy * o.cellY);
        }
    }
    std::stable_sort(rows.begin(), rows.end(), [](const json& a, const json& b) { return a["set_id"] < b["set_id"]; });
    for (auto& e : rows) out["placements"].push_back(e);

    std::string text = out.dump();
    if (pos.size() > 1) { std::ofstream f(pos[1]); f << text; }
    else std::cout << text << "\n";

    double util = bestN * Aset / (in.L * in.W);
    double secs = std::chrono::duration<double>(Clock::now() - t0).count();
    std::fprintf(stderr, "sets=%d/%d  util=%.2f%%  WA=%.2f  time=%.2fs\n",
                 bestN, upper, util * 100, in.L * in.W - bestN * Aset, secs);
    return 0;
}
