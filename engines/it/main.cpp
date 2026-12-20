// IT Hackathon 2026 - xep so do cat vai
// build: g++ -O3 -march=native -std=c++17 -pthread main.cpp clipper/*.cpp -I clipper -I . -o nest
// chay:  ./nest input.json output.json [--time 90] [--threads 0]
#include <bits/stdc++.h>
#include "json.hpp"
#include "clipper2/clipper.h"
#include "it_limit.hpp"
using namespace std;
using json = nlohmann::json;

const double GAP = 1.0;
const double D = GAP / 2 + 0.004;   // moi manh no ra D => 2 manh cach >= 1.008mm
const double MINSPAN = 2 * D;       // khe nho hon cai nay thi khong manh nao lot vua
const double X0 = -1.0;             // luoi bat dau tu x = -1
const double SAFE = 1e-6;
const double BIG = 1e5;
const double OVTOL = 0.005;   // chong <= 0.005mm theo y van con khe >= 1.003mm

struct Pt { double x, y; };
struct Span { double lo, hi; };

struct PieceType {
    string id;
    int qty;
    bool circle = false;
    double r = 0;
    vector<Pt> v;
    double area;
};

struct Raster {
    double ang;
    int ncols;
    vector<vector<Span>> cols;
    vector<int> order;
    double minxI;
    double minxRaw, maxxRaw, minyRaw, maxyRaw;
    double cx, cy;
};

double L, W, RES = 1.0, TIME_LIMIT = 100;
int NC, NROT = 2, WIN = 100, STRIDE = 2;
int STRIKE = 40;
double LOCR = 8;
int NSTRIKE = 3;
double GREEDY_FRAC = 0.15;
double GLOBP = 0.05;
double ALPHA = 0.1, RW0 = 150, RW1 = 650, MARGIN = 300;
vector<PieceType> types;
vector<vector<Raster>> rasters;
vector<int> nBase;   // so goc dung cho xep tham lam, cac goc sau chi dung cho GLS
int XROT = 12, NEN = 1;
double setArea;
chrono::steady_clock::time_point T0;
double elapsed() { return chrono::duration<double>(chrono::steady_clock::now() - T0).count(); }
double lastImprove = 0, STALL = 40;
bool timeUp() { return elapsed() > TIME_LIMIT || elapsed() - lastImprove > STALL; }

// ---------- hinh hoc ----------
vector<Pt> rotate(const vector<Pt>& v, double a) {
    double c = cos(a), s = sin(a);
    vector<Pt> r;
    for (auto& p : v) r.push_back({c * p.x - s * p.y, s * p.x + c * p.y});
    return r;
}

double polyArea(const vector<Pt>& v) {
    double s = 0;
    for (size_t i = 0, j = v.size() - 1; i < v.size(); j = i++) s += v[j].x * v[i].y - v[i].x * v[j].y;
    return s / 2;
}

void mergeSpans(vector<Span>& s, double tol) {
    sort(s.begin(), s.end(), [](const Span& a, const Span& b) { return a.lo < b.lo; });
    vector<Span> r;
    for (auto& x : s) {
        if (!r.empty() && x.lo <= r.back().hi + tol) r.back().hi = max(r.back().hi, x.hi);
        else r.push_back(x);
    }
    s = r;
}

// hinh chieu len truc y cua phan da giac nam trong dai x0..x1
vector<Span> stripProjection(const vector<Pt>& poly, double x0, double x1) {
    vector<Span> res;
    int n = poly.size();
    for (int i = 0; i < n; i++) {
        Pt p = poly[i], q = poly[(i + 1) % n];
        if (p.x > q.x) swap(p, q);
        if (q.x < x0 || p.x > x1) continue;
        double ya, yb;
        if (q.x - p.x < 1e-12) { ya = p.y; yb = q.y; }
        else {
            double ta = max(0.0, (x0 - p.x) / (q.x - p.x));
            double tb = min(1.0, (x1 - p.x) / (q.x - p.x));
            ya = p.y + (q.y - p.y) * ta;
            yb = p.y + (q.y - p.y) * tb;
        }
        res.push_back({min(ya, yb), max(ya, yb)});
    }
    for (double xl : {x0, x1}) {
        vector<double> ys;
        for (int i = 0; i < n; i++) {
            Pt p = poly[i], q = poly[(i + 1) % n];
            if ((p.x <= xl && xl < q.x) || (q.x <= xl && xl < p.x))
                ys.push_back(p.y + (q.y - p.y) * (xl - p.x) / (q.x - p.x));
        }
        sort(ys.begin(), ys.end());
        for (size_t i = 0; i + 1 < ys.size(); i += 2) res.push_back({ys[i], ys[i + 1]});
    }
    for (auto& s : res) { s.lo -= 1e-7; s.hi += 1e-7; }
    mergeSpans(res, MINSPAN);
    return res;
}

vector<Pt> inflate(const vector<Pt>& v) {
    Clipper2Lib::PathD path;
    for (auto& p : v) path.push_back({p.x, p.y});
    auto out = Clipper2Lib::InflatePaths({path}, D, Clipper2Lib::JoinType::Round, Clipper2Lib::EndType::Polygon, 2.0, 6, 0.0005);
    int best = 0;
    double ba = -1;
    for (int i = 0; i < (int)out.size(); i++) {
        double a = fabs(Clipper2Lib::Area(out[i]));
        if (a > ba) { ba = a; best = i; }
    }
    vector<Pt> r;
    for (auto& p : out[best]) r.push_back({p.x, p.y});
    return r;
}

Raster makeRaster(int t, double ang) {
    Raster R;
    R.ang = ang;
    vector<Pt> rp = rotate(types[t].v, ang);
    vector<Pt> ip = inflate(rp);
    double mnx = 1e18, mxx = -1e18;
    for (auto& p : ip) { mnx = min(mnx, p.x); mxx = max(mxx, p.x); }
    R.minxRaw = R.minyRaw = 1e18;
    R.maxxRaw = R.maxyRaw = -1e18;
    for (auto& p : rp) {
        R.minxRaw = min(R.minxRaw, p.x); R.maxxRaw = max(R.maxxRaw, p.x);
        R.minyRaw = min(R.minyRaw, p.y); R.maxyRaw = max(R.maxyRaw, p.y);
    }
    mnx -= 1e-6;
    R.minxI = mnx;
    R.ncols = (int)ceil((mxx - mnx) / RES - 1e-9);
    R.cols.resize(R.ncols);
    vector<pair<double, int>> key;
    for (int c = 0; c < R.ncols; c++) {
        R.cols[c] = stripProjection(ip, mnx + c * RES, mnx + (c + 1) * RES);
        double m = 0;
        for (auto& s : R.cols[c]) m = max(m, s.hi - s.lo);
        key.push_back({-m, c});
    }
    sort(key.begin(), key.end());
    vector<bool> used(R.ncols);
    for (int i = 0; i < min(4, R.ncols); i++) { R.order.push_back(key[i].second); used[key[i].second] = true; }
    for (int step = R.ncols; step >= 1; step /= 2)
        for (int c = 0; c < R.ncols; c += step)
            if (!used[c]) { used[c] = true; R.order.push_back(c); }
    double A = 0, sx = 0, sy = 0;
    for (size_t i = 0, j = rp.size() - 1; i < rp.size(); j = i++) {
        double cr = rp[j].x * rp[i].y - rp[i].x * rp[j].y;
        A += cr; sx += (rp[j].x + rp[i].x) * cr; sy += (rp[j].y + rp[i].y) * cr;
    }
    R.cx = sx / (3 * A);
    R.cy = sy / (3 * A);
    return R;
}

vector<double> candidateAngles(int t) {
    if (types[t].circle) return {0};
    vector<double> a;
    for (int k = 0; k < NROT; k++) a.push_back(2 * M_PI * k / NROT);
    // goc cho hop bao nho nhat
    auto& v = types[t].v;
    double bestA = 0, bestS = 1e18;
    for (size_t i = 0; i < v.size(); i++) {
        Pt p = v[i], q = v[(i + 1) % v.size()];
        double e = atan2(q.y - p.y, q.x - p.x);
        auto r = rotate(v, -e);
        double a1 = 1e18, a2 = -1e18, b1 = 1e18, b2 = -1e18;
        for (auto& z : r) { a1 = min(a1, z.x); a2 = max(a2, z.x); b1 = min(b1, z.y); b2 = max(b2, z.y); }
        double s = (a2 - a1) * (b2 - b1);
        if (s < bestS) { bestS = s; bestA = -e; }
    }
    for (int k = 0; k < 4; k++) a.push_back(bestA + k * M_PI / 2);
    for (auto& x : a) { x = fmod(x, 2 * M_PI); if (x < 0) x += 2 * M_PI; }
    sort(a.begin(), a.end());
    vector<double> r;
    for (double x : a) if (r.empty() || x - r.back() > 1e-3) r.push_back(x);
    if (r.size() > 1 && r.back() - r[0] > 2 * M_PI - 1e-3) r.pop_back();
    return r;
}

// ---------- tam vai ----------
struct Placed { int type, rk, X; double Y; bool alive; };
struct Occ { double lo, hi; int id; };

struct Sheet {
    vector<vector<Occ>> occ;
    vector<vector<Span>> free;
    vector<double> maxFree;
    vector<Placed> pl;

    void init() {
        occ.assign(NC, {});
        free.assign(NC, {{-BIG, W + BIG}});
        maxFree.assign(NC, W + 2 * BIG);
        pl.clear();
    }
    void recompute(int col) {
        auto& o = occ[col];
        sort(o.begin(), o.end(), [](const Occ& a, const Occ& b) { return a.lo < b.lo; });
        auto& f = free[col];
        f.clear();
        double cur = -BIG, m = 0;
        for (auto& x : o) {
            if (x.lo - cur >= MINSPAN) { f.push_back({cur, x.lo}); m = max(m, x.lo - cur); }
            cur = max(cur, x.hi);
        }
        if (W + BIG - cur >= MINSPAN) { f.push_back({cur, W + BIG}); m = max(m, W + BIG - cur); }
        maxFree[col] = m;
    }
    int add(int t, int rk, int X, double Y) {
        int id = pl.size();
        pl.push_back({t, rk, X, Y, true});
        const Raster& R = rasters[t][rk];
        for (int c = 0; c < R.ncols; c++) {
            for (auto& iv : R.cols[c]) occ[X + c].push_back({iv.lo + Y, iv.hi + Y, id});
            recompute(X + c);
        }
        return id;
    }
    void remove(int id) {
        Placed& p = pl[id];
        p.alive = false;
        const Raster& R = rasters[p.type][p.rk];
        for (int c = 0; c < R.ncols; c++) {
            auto& o = occ[p.X + c];
            o.erase(remove_if(o.begin(), o.end(), [id](const Occ& x) { return x.id == id; }), o.end());
            recompute(p.X + c);
        }
    }
    void revive(int id) {
        Placed p = pl[id];
        const Raster& R = rasters[p.type][p.rk];
        pl[id].alive = true;
        for (int c = 0; c < R.ncols; c++) {
            for (auto& iv : R.cols[c]) occ[p.X + c].push_back({iv.lo + p.Y, iv.hi + p.Y, id});
            recompute(p.X + c);
        }
    }
};

int minX(const Raster& R) { return max(0, (int)ceil((SAFE - R.minxRaw + R.minxI - X0) / RES)); }
int maxX(const Raster& R, double len) { return min((int)floor((len - SAFE - R.maxxRaw + R.minxI - X0) / RES), NC - R.ncols); }
double rightX(const Placed& p) { const Raster& R = rasters[p.type][p.rk]; return X0 + p.X * RES - R.minxI + R.maxxRaw; }
double centerX(const Placed& p) { const Raster& R = rasters[p.type][p.rk]; return X0 + p.X * RES - R.minxI + R.cx; }
double centerY(const Placed& p) { return p.Y + rasters[p.type][p.rk].cy; }

struct Worker {
    double ALPHA_T = 0.1;
    vector<Span> cur, tmp, al;
    mt19937 rng;
    double len;

    bool fitAt(const Sheet& S, const Raster& R, int X) {
        cur.clear();
        cur.push_back({SAFE - R.minyRaw, W - SAFE - R.maxyRaw});
        for (int c : R.order) {
            const auto& f = S.free[X + c];
            double mf = S.maxFree[X + c];
            for (const auto& iv : R.cols[c]) {
                double len = iv.hi - iv.lo;
                if (mf < len) return false;
                al.clear();
                for (const auto& s : f)
                    if (s.hi - s.lo >= len) al.push_back({s.lo - iv.lo, s.hi - iv.hi});
                tmp.clear();
                size_t i = 0, j = 0;
                while (i < cur.size() && j < al.size()) {
                    double lo = max(cur[i].lo, al[j].lo), hi = min(cur[i].hi, al[j].hi);
                    if (lo <= hi) tmp.push_back({lo, hi});
                    if (cur[i].hi < al[j].hi) i++; else j++;
                }
                swap(cur, tmp);
                if (cur.empty()) return false;
            }
        }
        return true;
    }

    // tim cho dat manh loai t, tam manh trong [xlo, xhi]. startX: cache cho lan xep dau
    bool findPlace(const Sheet& S, int t, double xlo, double xhi, double alpha, int& bk, int& bX, double& bY, vector<int>* startX) {
        double best = 1e18;
        bk = -1;
        for (int k = 0; k < nBase[t]; k++) {
            const Raster& R = rasters[t][k];
            double cxRel = X0 - R.minxI + R.cx;
            int a = max(minX(R), (int)floor((xlo - cxRel) / RES));
            int b = min(maxX(R, len), (int)ceil((xhi - cxRel) / RES));
            if (startX) a = max(a, (*startX)[k]);
            double cyMin = alpha * (SAFE - R.minyRaw + R.cy);
            bool found = false;
            int last = b;
            for (int X = a; X <= min(b, last); X += found ? STRIDE : 1) {
                if (X * RES + cxRel + cyMin > best) break;
                if (!fitAt(S, R, X)) {
                    if (!found && startX) (*startX)[k] = X + 1;
                    continue;
                }
                if (!found) { found = true; last = X + WIN; }
                double cxx = X * RES + cxRel;
                for (auto& iv : cur)
                    for (double y : {iv.lo, iv.hi}) {
                        double sc = cxx + alpha * (y + R.cy);
                        if (sc < best) { best = sc; bk = k; bX = X; bY = y; }
                    }
            }
        }
        return bk >= 0;
    }

    // nhac tung manh len, dat lai cho lech trai hon neu duoc
    void donTrai(Sheet& S) {
        vector<pair<double, int>> ds;
        for (int i = 0; i < (int)S.pl.size(); i++) if (S.pl[i].alive) ds.push_back({centerX(S.pl[i]), i});
        sort(ds.begin(), ds.end());
        for (auto& [cx, i] : ds) {
            if (elapsed() > TIME_LIMIT) return;
            Placed p = S.pl[i];
            S.remove(i);
            int k, X;
            double Y;
            if (findPlace(S, p.type, -1e9, cx - 2, ALPHA, k, X, Y, nullptr)) { S.pl[i].rk = k; S.pl[i].X = X; S.pl[i].Y = Y; }
            S.revive(i);
        }
    }

    // xep lan dau theo thu tu, manh khong vua thi bo vao unplaced
    void greedy(Sheet& S, const vector<int>& order, vector<int>& unplaced) {
        S.init();
        unplaced.clear();
        vector<vector<int>> startX(types.size());
        for (size_t t = 0; t < types.size(); t++)
            for (auto& R : rasters[t]) startX[t].push_back(minX(R));
        for (int t : order) {
            int k, X;
            double Y;
            if (findPlace(S, t, -1e9, 1e9, ALPHA_T, k, X, Y, &startX[t])) S.add(t, k, X, Y);
            else unplaced.push_back(t);
        }
    }
};

// ---------- tim kiem ----------
mutex mtx;
int bestN = 0;
vector<Placed> bestSol;

int countSets(const Sheet& S) {
    vector<int> c(types.size());
    for (auto& p : S.pl) if (p.alive) c[p.type]++;
    int n = INT_MAX;
    for (size_t t = 0; t < types.size(); t++) n = min(n, c[t] / types[t].qty);
    return n;
}

void report(const Sheet& S, int id) {
    int n = countSets(S);
    lock_guard<mutex> g(mtx);
    if (n > bestN) {
        bestN = n;
        bestSol.clear();
        for (auto& p : S.pl) if (p.alive) bestSol.push_back(p);
        lastImprove = elapsed();
        fprintf(stderr, "[%.1fs] t%d n = %d\n", elapsed(), id, n);
    }
}

vector<int> makeOrder(int n, mt19937& rng, double noise) {
    vector<pair<double, int>> v;
    uniform_real_distribution<double> U(-noise, noise);
    for (size_t t = 0; t < types.size(); t++) {
        double k = types[t].area * (1 + U(rng));
        for (int i = 0; i < n * types[t].qty; i++) v.push_back({-k, (int)t});
    }
    stable_sort(v.begin(), v.end());
    vector<int> r;
    for (auto& x : v) r.push_back(x.second);
    return r;
}

double sumArea(const vector<int>& v) {
    double s = 0;
    for (int t : v) s += types[t].area;
    return s;
}

struct Overlap {
    Worker& w;
    Sheet& S;
    int cap;
    vector<float> wt;
    mt19937& rng;
    uniform_real_distribution<double> U{0, 1};
    normal_distribution<double> N01{0, 1};
    vector<double> perJ;
    vector<int> touched;

    Overlap(Worker& w_, Sheet& S_, int nub) : w(w_), S(S_), rng(w_.rng) {
        int per = 0;
        for (auto& t : types) per += t.qty;
        const size_t checked = nestra::itCapacity(nub, per);
        if (checked == 0) throw length_error("GLS matrix exceeds memory limit");
        cap = static_cast<int>(checked);
        wt.assign(checked * checked, 1.0f);
        perJ.assign(cap, 0);
    }

    // tong chong lan (co trong so) cua manh i neu dat o (rk, X, Y). i da duoc go khoi tam vai
    double eval(int i, int t, int rk, int X, double Y, double cutoff, bool weighted, bool collect) {
        const Raster& R = rasters[t][rk];
        double sum = 0;
        const float* wi = &wt[(size_t)i * cap];
        for (int c : R.order) {
            const auto& oc = S.occ[X + c];
            if (oc.empty()) continue;
            for (const auto& iv : R.cols[c]) {
                double lo = iv.lo + Y, hi = iv.hi + Y;
                for (const auto& o : oc) {
                    if (o.id == i) continue;
                    double v = min(hi, o.hi) - max(lo, o.lo) - OVTOL;
                    if (v > 0) {
                        sum += weighted ? v * wi[o.id] : v;
                        if (collect) {
                            if (perJ[o.id] == 0) touched.push_back(o.id);
                            perJ[o.id] += v;
                        }
                    }
                }
            }
            if (sum > cutoff) return sum;
        }
        return sum;
    }

    bool clampPos(const Raster& R, int& X, double& Y) {
        int a = minX(R), b = maxX(R, w.len);
        if (a > b) return false;
        X = min(max(X, a), b);
        double ylo = SAFE - R.minyRaw, yhi = W - SAFE - R.maxyRaw;
        Y = min(max(Y, ylo), yhi);
        return true;
    }

    // dat manh i vao cho tot nhat, tra ve chong lan moi
    double move(int i) {
        Placed p = S.pl[i];
        int t = p.type;
        S.remove(i);
        // thu tim cho khong chong lan gan cho cu
        int bk = -1, bX = 0;
        double bY = 0, bd = 1e18;
        int DX = (int)(LOCR / RES);
        int k2 = rng() % rasters[t].size();
        for (size_t k = 0; k < rasters[t].size(); k++) {
            if ((int)k != p.rk && (int)k != k2) continue;
            const Raster& R = rasters[t][k];
            int a = max(minX(R), p.X - DX), b = min(maxX(R, w.len), p.X + DX);
            for (int X = a; X <= b; X++) {
                if (abs(X - p.X) * RES > bd) continue;
                if (!w.fitAt(S, R, X)) continue;
                for (auto& iv : w.cur) {
                    double y = min(max(p.Y, iv.lo), iv.hi);
                    double d = abs(X - p.X) * RES + fabs(y - p.Y) + (k == (size_t)p.rk ? 0 : 5);
                    if (d < bd) { bd = d; bk = k; bX = X; bY = y; }
                }
            }
        }
        if (bk >= 0) {
            S.pl[i].rk = bk; S.pl[i].X = bX; S.pl[i].Y = bY;
            S.revive(i);
            return 0;
        }
        // thu ca tam vai
        if (U(rng) < GLOBP) {
            int k, X;
            double Y;
            if (w.findPlace(S, t, -1e9, 1e9, ALPHA, k, X, Y, nullptr)) {
                S.pl[i].rk = k; S.pl[i].X = X; S.pl[i].Y = Y;
                S.revive(i);
                return 0;
            }
        }
        // khong co: tim cho chong lan it nhat
        int ck = p.rk, cX = p.X;
        double cY = p.Y;
        double best = eval(i, t, ck, cX, cY, 1e18, true, false);
        int nk = rasters[t].size();
        for (int s = 0; s < 60; s++) {
            int k = (U(rng) < 0.7) ? p.rk : rng() % nk;
            const Raster& R = rasters[t][k];
            int X;
            double Y;
            if (s < 15) {
                X = minX(R) + rng() % max(1, maxX(R, w.len) - minX(R) + 1);
                Y = SAFE - R.minyRaw + U(rng) * (W - R.maxyRaw + R.minyRaw);
            } else {
                double sg = s < 40 ? 40 : 10;
                X = p.X + (int)lround(N01(rng) * sg / RES);
                Y = p.Y + N01(rng) * sg;
            }
            if (!clampPos(R, X, Y)) continue;
            double v = eval(i, t, k, X, Y, best, true, false);
            if (v < best) { best = v; ck = k; cX = X; cY = Y; }
        }
        // tinh chinh
        const Raster& R = rasters[t][ck];
        for (double st = 8; st >= 0.05 && best > 0; ) {
            bool imp = false;
            int sx = max(1, (int)lround(st / RES));
            int cand[4][2] = {{sx, 0}, {-sx, 0}, {0, 1}, {0, -1}};
            for (auto& d : cand) {
                int X = cX + d[0];
                double Y = cY + d[1] * st;
                if (!clampPos(R, X, Y)) continue;
                double v = eval(i, t, ck, X, Y, best, true, false);
                if (v < best) { best = v; cX = X; cY = Y; imp = true; }
            }
            if (!imp) st /= 2;
        }
        S.pl[i].rk = ck; S.pl[i].X = cX; S.pl[i].Y = cY;
        S.revive(i);
        return best;
    }

    // them manh moi vao cho tot nhat
    void insert(int t) {
        int k, X;
        double Y;
        if (w.findPlace(S, t, -1e9, 1e9, ALPHA, k, X, Y, nullptr)) { S.add(t, k, X, Y); return; }
        int id = S.pl.size();
        double best = 1e18;
        int bk = 0, bX = 0;
        double bY = 0;
        for (int s = 0; s < 300; s++) {
            int kk = rng() % rasters[t].size();
            const Raster& R = rasters[t][kk];
            int XX = minX(R) + rng() % max(1, maxX(R, w.len) - minX(R) + 1);
            double YY = SAFE - R.minyRaw + U(rng) * (W - R.maxyRaw + R.minyRaw);
            double v = eval(id, t, kk, XX, YY, best, false, false);
            if (v < best) { best = v; bk = kk; bX = XX; bY = YY; }
        }
        S.add(t, bk, bX, bY);
    }

    // go chong lan, tra ve true neu het chong
    bool resolve(int tid, int maxStrike) {
        fill(wt.begin(), wt.begin() + (size_t)S.pl.size() * cap, 1.0f);
        Sheet bestS = S;
        double bestTot = 1e18;
        for (int strike = 0; strike < NSTRIKE; strike++) {
            int noimp = 0;
            while (noimp < maxStrike && !timeUp()) {
                vector<int> ovl;
                vector<pair<int, int>> prs;
                vector<double> pv;
                double tot = 0, mx = 0;
                for (int i = 0; i < (int)S.pl.size(); i++) {
                    auto& p = S.pl[i];
                    if (!p.alive) continue;
                    touched.clear();
                    double v = eval(i, p.type, p.rk, p.X, p.Y, 1e18, false, true);
                    for (int j : touched) {
                        if (j > i) { prs.push_back({i, j}); pv.push_back(perJ[j]); mx = max(mx, perJ[j]); }
                        perJ[j] = 0;
                    }
                    if (v > 0) { ovl.push_back(i); tot += v; }
                }
                if (ovl.empty()) return true;
                for (size_t q = 0; q < prs.size(); q++) {
                    size_t a = (size_t)prs[q].first * cap + prs[q].second, b = (size_t)prs[q].second * cap + prs[q].first;
                    float nw = min(1e5f, (float)(wt[a] * (1.2 + 0.8 * pv[q] / mx)));
                    wt[a] = wt[b] = nw;
                }
                if (tot < bestTot) {
                    if (tot < bestTot * 0.98) noimp = 0; else noimp++;
                    bestTot = tot;
                    bestS = S;
                } else noimp++;
                shuffle(ovl.begin(), ovl.end(), rng);
                for (int i : ovl) move(i);
            }
            S = bestS;
        }
        return false;
    }

    double usedLen() {
        double m = 0;
        for (auto& p : S.pl) if (p.alive) m = max(m, rightX(p));
        return m;
    }

    void compact() {
        Sheet S2;
        S2.init();
        for (auto& p : S.pl) if (p.alive) S2.add(p.type, p.rk, p.X, p.Y);
        S = S2;
    }

    void run(vector<int> un, int tid) {
        int nub = (int)(L * W / setArea + 1e-9);
        while (!timeUp()) {
            // them manh con thieu vao dai vai dai hon
            compact();
            if ((int)(S.pl.size() + un.size()) >= cap) return;
            w.len = 2 * L - 2;
            sort(un.begin(), un.end(), [](int a, int b) { return types[a].area > types[b].area; });
            for (int t : un) {
                int k, X;
                double Y;
                if (w.findPlace(S, t, -1e9, 1e9, ALPHA, k, X, Y, nullptr)) S.add(t, k, X, Y);
            }
            un.clear();
            double cur = usedLen();
            int goal = countSets(S);
            double r = 0.01;
            while (cur > L && !timeUp()) {
                Sheet good = S;
                double tl = max(L, cur * (1 - r));
                w.len = tl;
                for (int i = 0; i < (int)S.pl.size(); i++) {
                    auto& p = S.pl[i];
                    if (!p.alive || rightX(p) <= tl) continue;
                    S.remove(i);
                    S.pl[i].X = maxX(rasters[p.type][p.rk], tl);
                    S.revive(i);
                }
                if (resolve(tid, STRIKE)) {
                    cur = usedLen();
                    r = min(0.02, r * 1.5);
                    lastImprove = elapsed();
                    compact();
                    if (tid == 0) fprintf(stderr, "  [%.1fs] dang thu %d bo: can dai %.0f mm (can <= %.0f)\n", elapsed(), bestN + 1, cur, L);
                } else {
                    S = good;
                    r *= 0.5;
                    if (r * cur < 2) r = 0.004;
                }
            }
            if (cur > L) return;
            w.len = L;
            report(S, tid);
            if (countSets(S) >= nub) return;
            for (size_t t = 0; t < types.size(); t++)
                for (int i = 0; i < types[t].qty; i++) un.push_back(t);
        }
    }
};

void workerLoop(int id, int nub) {
    Worker w;
    w.len = L;
    w.rng.seed(1000 + id * 7919);
    mt19937& rng = w.rng;
    uniform_real_distribution<double> U(0, 1);
    Sheet S;
    vector<int> un;

    // buoc 1: xep tham lam vai lan
    double bestUn = 1e18;
    Sheet start;
    vector<int> startUn;
    int localN = 0;
    double gT = NSTRIKE == 0 ? TIME_LIMIT : TIME_LIMIT * GREEDY_FRAC;
    for (int it = 0; it == 0 || (elapsed() < gT && !timeUp()); it++) {
        int T = it == 0 ? nub : min(nub, max(localN, bestN) + 1);
        vector<int> ord = makeOrder(T, rng, it == 0 && id == 0 ? 0 : 0.3);
        int sw = it == 0 ? 0 : rng() % 10;
        for (int q = 0; q < sw; q++) { int a = rng() % ord.size(), b = min<int>(ord.size() - 1, a + 1 + rng() % 10); swap(ord[a], ord[b]); }
        if (it > 0) w.ALPHA_T = (rng() % 3 == 0) ? 0.3 : 0.1; else w.ALPHA_T = ALPHA;
        w.greedy(S, ord, un);
        report(S, id);
        int n = countSets(S);
        localN = max(localN, n);
        // muc tieu n+1 bo: bo manh thua, giu lai manh con thieu
        int goal = min(nub, max(n, bestN) + 1);
        vector<int> cnt(types.size()), c2(types.size());
        vector<int> keepUn;
        for (int i = 0; i < (int)S.pl.size(); i++) {
            int t = S.pl[i].type;
            if (c2[t]++ >= goal * types[t].qty) S.remove(i);
            else cnt[t]++;
        }
        for (int t : un) if (cnt[t]++ < goal * types[t].qty) keepUn.push_back(t);
        double a = sumArea(keepUn);
        if (a < bestUn) { bestUn = a; start = S; startUn = keepUn; }
    }
    if (bestUn > 1e17 || NSTRIKE == 0) return;
    S = start;
    un = startUn;
    if (NEN) w.donTrai(S);

    // buoc 2: them 1 bo roi go chong lan (guided local search)
    Overlap ov(w, S, nub);
    ov.run(un, id);
}

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "dung: nest input.json output.json [--time s] [--threads k]\n"); return 1; }
    T0 = chrono::steady_clock::now();
    int nth = 0;
    for (int i = 3; i + 1 < argc; i++) {
        string a = argv[i];
        if (a == "--time") TIME_LIMIT = atof(argv[++i]);
        else if (a == "--res") RES = atof(argv[++i]);
        else if (a == "--rot") NROT = atoi(argv[++i]);
        else if (a == "--threads") nth = atoi(argv[++i]);
        else if (a == "--alpha") ALPHA = atof(argv[++i]);
        else if (a == "--win") WIN = atoi(argv[++i]);
        else if (a == "--stride") STRIDE = atoi(argv[++i]);
        else if (a == "--strike") STRIKE = atoi(argv[++i]);
        else if (a == "--locr") LOCR = atof(argv[++i]);
        else if (a == "--stall") STALL = atof(argv[++i]);
        else if (a == "--xrot") XROT = atoi(argv[++i]);
        else if (a == "--frac") GREEDY_FRAC = atof(argv[++i]);
        else if (a == "--nen") NEN = atoi(argv[++i]);
        else if (a == "--ns") NSTRIKE = atoi(argv[++i]);
        else if (a == "--glob") GLOBP = atof(argv[++i]);
        else if (a == "--rw0") RW0 = atof(argv[++i]);
        else if (a == "--rw1") RW1 = atof(argv[++i]);
        else if (a == "--margin") MARGIN = atof(argv[++i]);
    }
    json in = json::parse(ifstream(argv[1]));
    L = in["L"];
    W = in["W"];
    for (auto& p : in["pieces"]) {
        PieceType t;
        t.id = p["id"];
        t.qty = p["quantity"];
        if (p.contains("radius")) {
            t.circle = true;
            t.r = p["radius"];
            int m = 96;
            double R = t.r / cos(M_PI / m) + 1e-6;   // da giac bao ngoai hinh tron
            for (int i = 0; i < m; i++) t.v.push_back({R * cos(2 * M_PI * i / m), R * sin(2 * M_PI * i / m)});
            t.area = M_PI * t.r * t.r;
        } else {
            for (auto& q : p["vertices"]) t.v.push_back({q[0], q[1]});
            t.area = fabs(polyArea(t.v));
        }
        types.push_back(t);
    }
    setArea = 0;
    size_t per = 0;
    for (auto& t : types) {
        if (t.qty <= 0 || t.qty > 40 || per + t.qty > 40) return 2;
        per += t.qty;
        setArea += t.area * t.qty;
    }
    const double upper = floor(L * W / setArea + 1e-9);
    if (!nestra::itCapacity(upper, per)) {
        fprintf(stderr, "Inventory exceeds safe GLS capacity\n");
        return 2;
    }
    NC = (int)floor((2 * L - 2 * X0) / RES);

    bool ok = true;
    rasters.resize(types.size());
    for (size_t t = 0; t < types.size(); t++) {
        for (double a : candidateAngles(t)) {
            Raster R = makeRaster(t, a);
            if (R.maxyRaw - R.minyRaw <= W - 2 * SAFE && R.maxxRaw - R.minxRaw <= L - 2 * SAFE) rasters[t].push_back(R);
        }
        nBase.push_back(rasters[t].size());
        // them goc cho GLS
        if (!types[t].circle)
            for (int q = 0; q < XROT; q++) {
                double a = 2 * M_PI * q / XROT;
                bool trung = false;
                for (auto& R : rasters[t]) if (fabs(remainder(R.ang - a, 2 * M_PI)) < 0.02) trung = true;
                if (trung) continue;
                Raster R = makeRaster(t, a);
                if (R.maxyRaw - R.minyRaw <= W - 2 * SAFE && R.maxxRaw - R.minxRaw <= L - 2 * SAFE) rasters[t].push_back(R);
            }
        if (rasters[t].empty()) ok = false;
    }
    int nub = static_cast<int>(upper);
    fprintf(stderr, "can tren n = %d, chuan bi %.2fs\n", nub, elapsed());

    if (ok && nub > 0) {
        nth = clamp(nth, 1, 4);
        vector<thread> th;
        for (int i = 0; i < nth; i++) th.emplace_back(workerLoop, i, nub);
        for (auto& x : th) x.join();
    }

    // ghi ket qua, chi giu bo du manh
    vector<int> used(types.size());
    vector<string> lines;
    for (auto& p : bestSol) {
        int t = p.type;
        if (used[t] >= bestN * types[t].qty) continue;
        int sid = used[t] / types[t].qty + 1;
        used[t]++;
        const Raster& R = rasters[t][p.rk];
        double tx = X0 + p.X * RES - R.minxI, ty = p.Y;
        char buf[128];
        string s = "{\"set_id\": " + to_string(sid) + ", \"piece_id\": " + json(types[t].id).dump() + ", ";
        if (types[t].circle) {
            snprintf(buf, sizeof buf, "\"center\": [%.10f, %.10f]}", tx, ty);
            s += buf;
        } else {
            auto rp = rotate(types[t].v, R.ang);
            s += "\"vertices\": [";
            for (size_t i = 0; i < rp.size(); i++) {
                snprintf(buf, sizeof buf, "%s[%.10f, %.10f]", i ? ", " : "", rp[i].x + tx, rp[i].y + ty);
                s += buf;
            }
            s += "]}";
        }
        lines.push_back(s);
    }
    FILE* f = fopen(argv[2], "w");
    fprintf(f, "{\"placements\": [\n");
    for (size_t i = 0; i < lines.size(); i++) fprintf(f, "%s%s\n", lines[i].c_str(), i + 1 < lines.size() ? "," : "");
    fprintf(f, "]}\n");
    fclose(f);
    fprintf(stderr, "n = %d, WA = %.2f, ti le = %.4f, thoi gian %.1fs\n", bestN, L * W - bestN * setArea, bestN * setArea / (L * W), elapsed());
    return 0;
}
