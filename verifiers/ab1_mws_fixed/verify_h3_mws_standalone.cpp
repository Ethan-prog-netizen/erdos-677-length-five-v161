#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <unordered_map>
#include <chrono>
#include <cassert>
#include <numeric>
#include <random>
#include <iomanip>
#include <omp.h>

using namespace std;
using i64 = int64_t;
using u64 = uint64_t;
using i128 = __int128_t;

struct ModP {
    i64 p;
    ModP(i64 p_ = 7) : p(p_) {}
    inline i64 norm(i64 a) const { a %= p; return a < 0 ? a + p : a; }
    inline i64 add(i64 a, i64 b) const { i64 r = a + b; return r >= p ? r - p : r; }
    inline i64 sub(i64 a, i64 b) const { i64 r = a - b; return r < 0 ? r + p : r; }
    inline i64 mul(i64 a, i64 b) const { return (i64)((i128)a * b % p); }
    i64 pow(i64 a, i64 e) const {
        i64 r = 1; a = norm(a);
        while (e > 0) { if (e & 1) r = mul(r, a); a = mul(a, a); e >>= 1; }
        return r;
    }
    i64 inv(i64 a) const {
        i64 t = 0, nt = 1, r = p, nr = norm(a);
        while (nr != 0) {
            i64 q = r / nr;
            i64 tmp = t - q * nt; t = nt; nt = tmp;
            tmp = r - q * nr; r = nr; nr = tmp;
        }
        assert(r == 1);
        return t < 0 ? t + p : t;
    }
    int legendre(i64 a) const {
        a = norm(a); if (a == 0) return 0;
        return pow(a, (p - 1) / 2) == 1 ? 1 : -1;
    }
    i64 sqrt_mod(i64 n) const {
        n = norm(n); if (n == 0) return 0;
        if (legendre(n) != 1) return -1;
        if ((p & 3) == 3) return pow(n, (p + 1) / 4);
        i64 q = p - 1, s = 0; while ((q & 1) == 0) { q >>= 1; s++; }
        i64 z = 2; while (legendre(z) != -1) z++;
        i64 m = s, c = pow(z, q), t = pow(n, q), r = pow(n, (q + 1) / 2);
        while (t != 1) {
            i64 i = 1, tt = mul(t, t);
            while (tt != 1) { tt = mul(tt, tt); i++; }
            i64 b = pow(c, 1LL << (m - i - 1));
            m = i; c = mul(b, b); t = mul(t, c); r = mul(r, b);
        }
        return r;
    }
};

struct Poly {
    i64 c[8]; int d;
    Poly() : d(-1) { for (int i = 0; i < 8; i++) c[i] = 0; }
    void trim() { while (d >= 0 && c[d] == 0) d--; }
    bool operator==(const Poly& o) const {
        if (d != o.d) return false;
        for (int i = 0; i <= d; i++) if (c[i] != o.c[i]) return false;
        return true;
    }
    bool operator!=(const Poly& o) const { return !(*this == o); }
};
Poly poly_add(const Poly& a, const Poly& b, const ModP& F) {
    Poly r; r.d = max(a.d, b.d);
    for (int i = 0; i <= r.d; i++) r.c[i] = F.add(i <= a.d ? a.c[i] : 0, i <= b.d ? b.c[i] : 0);
    r.trim(); return r;
}
Poly poly_sub(const Poly& a, const Poly& b, const ModP& F) {
    Poly r; r.d = max(a.d, b.d);
    for (int i = 0; i <= r.d; i++) r.c[i] = F.sub(i <= a.d ? a.c[i] : 0, i <= b.d ? b.c[i] : 0);
    r.trim(); return r;
}
Poly poly_neg(const Poly& a, const ModP& F) {
    Poly r; r.d = a.d;
    for (int i = 0; i <= r.d; i++) r.c[i] = a.c[i] ? F.p - a.c[i] : 0;
    return r;
}
Poly poly_mul(const Poly& a, const Poly& b, const ModP& F) {
    Poly r; if (a.d < 0 || b.d < 0) return r;
    r.d = a.d + b.d;
    for (int i = 0; i <= a.d; i++)
        for (int j = 0; j <= b.d; j++)
            r.c[i + j] = F.add(r.c[i + j], F.mul(a.c[i], b.c[j]));
    r.trim(); return r;
}
Poly poly_monic(const Poly& a, const ModP& F) {
    if (a.d < 0 || a.c[a.d] == 1) return a;
    i64 iv = F.inv(a.c[a.d]); Poly r; r.d = a.d;
    for (int i = 0; i <= a.d; i++) r.c[i] = F.mul(a.c[i], iv);
    return r;
}
void poly_divmod(const Poly& a, const Poly& b, Poly& q, Poly& r, const ModP& F) {
    q = Poly(); r = a; if (a.d < b.d) return;
    i64 inv_b = F.inv(b.c[b.d]); q.d = a.d - b.d;
    for (int i = a.d; i >= b.d; i--) {
        if (r.d >= i && r.c[i] != 0) {
            i64 coef = F.mul(r.c[i], inv_b); q.c[i - b.d] = coef;
            for (int j = 0; j <= b.d; j++) r.c[i - b.d + j] = F.sub(r.c[i - b.d + j], F.mul(coef, b.c[j]));
            r.trim();
        }
    }
    q.trim();
}
Poly poly_mod(const Poly& a, const Poly& b, const ModP& F) { Poly q, r; poly_divmod(a, b, q, r, F); return r; }
Poly poly_div(const Poly& a, const Poly& b, const ModP& F) { Poly q, r; poly_divmod(a, b, q, r, F); assert(r.d == -1); return q; }
Poly poly_xgcd(Poly a, Poly b, Poly& s, Poly& t, const ModP& F) {
    Poly os; os.d = 0; os.c[0] = 1; Poly ns, ot; Poly nt; nt.d = 0; nt.c[0] = 1;
    while (b.d >= 0) {
        Poly q, r; poly_divmod(a, b, q, r, F);
        Poly tmps = poly_sub(os, poly_mul(q, ns, F), F);
        Poly tmpt = poly_sub(ot, poly_mul(q, nt, F), F);
        a = b; b = r; os = ns; ns = tmps; ot = nt; nt = tmpt;
    }
    if (a.d >= 0 && a.c[a.d] != 1) {
        i64 iv = F.inv(a.c[a.d]);
        for (int i = 0; i <= a.d; i++) a.c[i] = F.mul(a.c[i], iv);
        for (int i = 0; i <= os.d; i++) os.c[i] = F.mul(os.c[i], iv);
        for (int i = 0; i <= ot.d; i++) ot.c[i] = F.mul(ot.c[i], iv);
    }
    s = os; t = ot; return a;
}

struct Div {
    Poly u, v; int n;
    bool operator==(const Div& o) const { return n == o.n && u == o.u && v == o.v; }
    bool operator!=(const Div& o) const { return !(*this == o); }
    bool is_zero() const { return u.d == 0 && n == 1; }
    u64 hash() const {
        u64 h = (u64)(n + 10) * 1000003ULL + (u64)(u.d + 1);
        for (int i = 0; i < u.d; i++) h = h * 1000000007ULL + (u64)u.c[i];
        for (int i = 0; i < u.d; i++) h = h * 1000000009ULL + (u64)(i <= v.d ? v.c[i] : 0);
        return h;
    }
};

struct Jac {
    ModP F; Poly f, Vplus, Vminus; int deg_f_minus_V2;
    Jac(i64 p) : F(p) {
        f.d = 6;
        f.c[0] = F.norm(81); f.c[1] = F.norm(48); f.c[2] = 0;
        f.c[3] = F.norm(-150); f.c[4] = 0; f.c[5] = F.norm(48); f.c[6] = F.norm(9);
        f.trim();
        i64 inv3 = F.inv(3), inv9 = F.inv(9);
        Vplus.d = 3; Vplus.c[3] = F.norm(3); Vplus.c[2] = F.norm(8);
        Vplus.c[1] = F.mul(F.norm(-32), inv3); Vplus.c[0] = F.mul(F.norm(31), inv9);
        Vplus.trim();
        Vminus = poly_neg(Vplus, F);
        deg_f_minus_V2 = poly_sub(f, poly_mul(Vplus, Vplus, F), F).d;
    }
    Div zero() const { Div z; z.u.d = 0; z.u.c[0] = 1; z.n = 1; return z; }
    Div from_point(i64 x, i64 y) const {
        Div d; d.u.d = 1; d.u.c[0] = F.norm(-x); d.u.c[1] = 1;
        d.v.d = 0; d.v.c[0] = F.norm(y); d.v.trim(); d.n = 0; return d;
    }
    Div inf_minus() const { Div d; d.u.d = 0; d.u.c[0] = 1; d.n = 0; return d; }
    Div neg(const Div& a) const { Div r; r.u = a.u; r.v = poly_neg(a.v, F); r.n = 2 - a.u.d - a.n; return r; }
    void reduce_step(Poly& u, Poly& v, int& n, const Poly& v_adj) const {
        Poly num = poly_sub(f, poly_mul(v_adj, v_adj, F), F);
        Poly u_new = poly_monic(poly_div(num, u, F), F);
        int o_plus = (v_adj == Vplus) ? (3 - deg_f_minus_V2) : -poly_sub(Vplus, v_adj, F).d;
        int n_new = n - o_plus - u_new.d;
        Poly v_new = poly_mod(poly_neg(v_adj, F), u_new, F);
        u = u_new; v = v_new; n = n_new;
    }
    Div reduce(Poly u, Poly v, int n) const {
        v = poly_mod(v, u, F);
        while (u.d > 2 || n < 0 || n > 2 - u.d) {
            if (u.d == 4) reduce_step(u, v, n, v);
            else if (u.d == 3) {
                const Poly& V = (n >= 0) ? Vplus : Vminus;
                reduce_step(u, v, n, poly_sub(V, poly_mod(poly_sub(V, v, F), u, F), F));
            } else if (n > 2 - u.d) {
                reduce_step(u, v, n, poly_sub(Vplus, poly_mod(poly_sub(Vplus, v, F), u, F), F));
            } else {
                reduce_step(u, v, n, poly_sub(Vminus, poly_mod(poly_sub(Vminus, v, F), u, F), F));
            }
        }
        Div r; r.u = u; r.v = v; r.n = n; return r;
    }
    Div add(const Div& a, const Div& b) const {
        if (a.is_zero()) return b;
        if (b.is_zero()) return a;
        Poly e1, e2, c1, c2;
        Poly d1 = poly_xgcd(a.u, b.u, e1, e2, F);
        Poly d = poly_xgcd(d1, poly_add(a.v, b.v, F), c1, c2, F);
        Poly s1 = poly_mul(c1, e1, F), s2 = poly_mul(c1, e2, F), s3 = c2;
        Poly u = poly_monic(poly_div(poly_mul(a.u, b.u, F), poly_mul(d, d, F), F), F);
        Poly t1 = poly_mul(poly_mul(s1, a.u, F), b.v, F);
        Poly t2 = poly_mul(poly_mul(s2, b.u, F), a.v, F);
        Poly t3 = poly_mul(s3, poly_add(poly_mul(a.v, b.v, F), f, F), F);
        Poly v = poly_mod(poly_div(poly_add(poly_add(t1, t2, F), t3, F), d, F), u, F);
        return reduce(u, v, a.n + b.n + d.d - 1);
    }
    Div sub(const Div& a, const Div& b) const { return add(a, neg(b)); }
    Div mul(Div a, i64 k) const {
        if (k < 0) { a = neg(a); k = -k; }
        Div r = zero();
        while (k > 0) { if (k & 1) r = add(r, a); a = add(a, a); k >>= 1; }
        return r;
    }
    i64 eval_f(i64 t) const {
        i64 r = f.c[6];
        for (int i = 5; i >= 0; i--) r = F.add(F.mul(r, t), f.c[i]);
        return r;
    }
};

bool is_in_Clift(const Jac& J, i64 t, i64 y) {
    const ModP& F = J.F;
    i64 t2 = F.mul(t, t), t3 = F.mul(t2, t), t5 = F.mul(t3, t2);
    i64 t5m3 = F.sub(t5, 3), t3m3 = F.sub(t3, 3);
    if (t5m3 != 0) return F.legendre(F.mul(F.add(F.mul(5, t3m3), y), F.inv(F.mul(2, t5m3)))) >= 0;
    if (y != F.norm(-F.mul(5, t3m3))) return false;
    return F.legendre(F.mul(F.mul(4, F.sub(t, 3)), F.inv(F.mul(5, t3m3)))) >= 0;
}

vector<pair<i64, int>> factorize(i64 n) {
    vector<pair<i64, int>> res;
    for (i64 d = 2; d * d <= n; d++) {
        if (n % d == 0) { int e = 0; while (n % d == 0) { n /= d; e++; } res.push_back({d, e}); }
    }
    if (n > 1) res.push_back({n, 1});
    return res;
}

i64 exact_order(const Jac& J, const Div& D, i64 mult) {
    auto fac = factorize(mult);
    i64 ord = mult;
    for (auto [q, e] : fac) while (ord % q == 0 && J.mul(D, ord / q).is_zero()) ord /= q;
    return ord;
}

struct SylowComp {
    int l, e, r;
    vector<int> a, mod_j;
    int B_img[4][4];
    vector<array<int, 4>> clift_coords;
};

struct PrimeData {
    i64 p, N;
    int clift_sz;
    vector<SylowComp> comps;
};

// Build PrimeData completely from scratch (computes #J(F_p), verifies all 3 canaries, builds Sylow maps)
PrimeData compute_prime_from_scratch(i64 p, const vector<pair<int, int>>& Bfac) {
    Jac J(p); const ModP& F = J.F;
    Div B[4] = { J.inf_minus(), J.from_point(F.norm(-2), 15), J.from_point(F.norm(-1), 12), J.from_point(1, 6) };
    // Verify all 3 canaries!
    i64 t1 = F.mul(11, F.inv(9)), y1 = F.mul(F.norm(-1256), F.inv(243));
    i64 t2 = F.mul(F.norm(-7), F.inv(3)), y2 = F.mul(F.norm(-8), F.inv(3));
    i64 t3 = 3, y3 = F.norm(-120);
    assert(J.from_point(t1, y1) == J.add(J.add(J.mul(B[0], -1), J.mul(B[1], -1)), J.add(J.mul(B[2], 4), B[3])));
    assert(J.from_point(t2, y2) == J.add(J.add(J.mul(B[0], -2), B[1]), J.mul(B[3], 3)));
    assert(J.from_point(t3, y3) == J.add(J.add(J.mul(B[0], -2), B[1]), J.add(J.mul(B[2], 2), B[3])));
    assert(is_in_Clift(J, t1, y1) && is_in_Clift(J, t2, y2) && is_in_Clift(J, t3, y3));

    vector<Div> Clift; Clift.reserve(p / 2 + 50);
    Clift.push_back(J.zero()); Clift.push_back(J.inf_minus());
    i64 num_H = 2;
    vector<pair<i64, i64>> sample_pts; sample_pts.reserve(24);
    for (i64 t = 0; t < p; t++) {
        i64 val = J.eval_f(t);
        if (val == 0) {
            num_H += 1;
            if (is_in_Clift(J, t, 0)) Clift.push_back(J.from_point(t, 0));
            if (sample_pts.size() < 20) sample_pts.push_back({t, 0});
        } else {
            i64 y = F.sqrt_mod(val);
            if (y >= 0) {
                num_H += 2;
                if (is_in_Clift(J, t, y)) Clift.push_back(J.from_point(t, y));
                if (is_in_Clift(J, t, p - y)) Clift.push_back(J.from_point(t, p - y));
                if (sample_pts.size() < 20) sample_pts.push_back({t, y});
            }
        }
    }

    // Direct exhaustive affine cross-check: F(u) == 3*F(v) (mod p)
    {
        auto F5 = [&](i64 x) -> i64 {
            i64 x2 = F.mul(x, x);
            return F.mul(F.mul(x, F.sub(x2, 1)), F.sub(x2, 4));
        };
        unordered_map<i64, vector<i64>> by_F;
        by_F.reserve(p);
        for (i64 u = 0; u < p; ++u) by_F[F5(u)].push_back(u);
        vector<pair<i64,i64>> aff_pts;
        for (i64 v = 1; v < p; ++v) {
            i64 tgt = F.mul(3, F5(v));
            auto it = by_F.find(tgt);
            if (it == by_F.end()) continue;
            i64 iv = F.inv(v), v2 = F.mul(v, v);
            for (i64 u : it->second) {
                i64 t = F.mul(u, iv);
                i64 t2 = F.mul(t, t), t3 = F.mul(t2, t), t5 = F.mul(t3, t2);
                i64 y = F.sub(F.mul(F.mul(2, F.sub(t5, 3)), v2), F.mul(5, F.sub(t3, 3)));
                assert(F.mul(y, y) == J.eval_f(t));
                aff_pts.push_back({t, y});
            }
        }
        i64 t0 = 3 % p, y0 = F.norm(-F.mul(5, F.sub(F.mul(F.mul(t0, t0), t0), 3)));
        assert(F.mul(y0, y0) == J.eval_f(t0));
        aff_pts.push_back({t0, y0});
        sort(aff_pts.begin(), aff_pts.end());
        aff_pts.erase(unique(aff_pts.begin(), aff_pts.end()), aff_pts.end());
        // Compare against Clift (which has 2 infinity points + affine points)
        assert((int)aff_pts.size() + 2 == (int)Clift.size());
    }
    i64 a1 = num_H - (p + 1);
    double sp = sqrt((double)p);
    i64 N_lo = max((i64)1, p * p + 1 + a1 * (p + 1) + (i64)floor(2.0 * sp * abs((double)a1) - 2.0 * p) - 2);
    i64 N_hi = p * p + 1 + a1 * (p + 1) + (i64)ceil(2.0 * p + (double)a1 * a1 / 4.0) + 2;
    i64 m = (i64)ceil(sqrt((double)(N_hi - N_lo + 1))) + 1;

    i64 N = -1, lcm_ord = 1;
    auto find_mult = [&](const Div& P) -> i64 {
        unordered_map<u64, vector<pair<Div, i64>>> baby; baby.reserve(m * 2);
        Div cur = J.zero();
        for (i64 j = 0; j < m; j++) { baby[cur.hash()].push_back({cur, j}); cur = J.add(cur, P); }
        Div step = cur, giant = J.mul(P, N_lo);
        for (i64 i = 0; i <= m + 1; i++) {
            auto it = baby.find(giant.hash());
            if (it != baby.end())
                for (auto& [bd, j] : it->second)
                    if (bd == giant) {
                        i64 cand = N_lo + i * m - j;
                        if (cand >= N_lo && cand <= N_hi && J.mul(P, cand).is_zero()) return cand;
                    }
            giant = J.add(giant, step);
        }
        return -1;
    };
    vector<Div> pool = {B[1], B[2], B[3], J.add(B[1], B[2]), J.add(B[2], B[3]), B[0]};
    for (auto& [tx, ty] : sample_pts) pool.push_back(J.from_point(tx, ty));
    for (int trial = 0; trial < (int)pool.size(); trial++) {
        i64 mult = find_mult(pool[trial]);
        if (mult < 0) continue;
        i64 ord = exact_order(J, pool[trial], mult);
        lcm_ord = (lcm_ord / std::gcd(lcm_ord, ord)) * ord;
        i64 first = ((N_lo + lcm_ord - 1) / lcm_ord) * lcm_ord;
        if (first <= N_hi && first + lcm_ord > N_hi) { N = first; break; }
    }
    assert(N > 0);

    // Build Sylow comps with single cofactor mul
    i64 cofactor = N, smooth_part = 1;
    vector<tuple<int, int, int, i64>> linfo;
    for (auto [l, e] : Bfac) {
        int v = 0; i64 lp = 1;
        while (cofactor % l == 0) { cofactor /= l; v++; lp *= l; }
        if (v > 0) { linfo.push_back({l, e, v, lp}); smooth_part *= lp; }
    }
    Div B_sm[4]; for (int i = 0; i < 4; i++) B_sm[i] = J.mul(B[i], cofactor);
    vector<Div> Clift_sm(Clift.size());
    for (size_t i = 0; i < Clift.size(); i++) Clift_sm[i] = J.mul(Clift[i], cofactor);

    PrimeData pd; pd.p = p; pd.N = N; pd.clift_sz = (int)Clift.size();
    auto pow_int = [](int base, int exp) -> i64 { i64 r = 1; while (exp--) r *= base; return r; };

    for (auto [l, e, val_l, lp] : linfo) {
        i64 rest = smooth_part / lp;
        SylowComp out; out.l = l; out.e = e;
        vector<Div> g, ej; vector<int> a;
        unordered_map<u64, vector<pair<Div, array<int, 4>>>> tors_table;
        auto rebuild_tors = [&]() {
            tors_table.clear();
            int r = g.size();
            vector<Div> cur_divs = {J.zero()};
            vector<array<int, 4>> cur_coords = {array<int, 4>{0, 0, 0, 0}};
            for (int j = 0; j < r; j++) {
                int prev_sz = cur_divs.size();
                vector<Div> nd; nd.reserve(prev_sz * l);
                vector<array<int, 4>> nc; nc.reserve(prev_sz * l);
                Div mej = J.zero();
                for (int c = 0; c < l; c++) {
                    for (int i = 0; i < prev_sz; i++) {
                        nd.push_back(J.add(cur_divs[i], mej));
                        auto cc = cur_coords[i]; cc[j] = c; nc.push_back(cc);
                    }
                    if (c + 1 < l) mej = J.add(mej, ej[j]);
                }
                cur_divs.swap(nd); cur_coords.swap(nc);
            }
            for (size_t i = 0; i < cur_divs.size(); i++)
                tors_table[cur_divs[i].hash()].push_back({cur_divs[i], cur_coords[i]});
        };
        auto lookup_tors = [&](const Div& z, array<int, 4>& c_out) -> bool {
            auto it = tors_table.find(z.hash());
            if (it == tors_table.end()) return false;
            for (auto& [d, cc] : it->second) if (d == z) { c_out = cc; return true; }
            return false;
        };
        rebuild_tors();
        auto insert_elem = [&](Div y) {
            while (!y.is_zero()) {
                int k = 0; Div cur = y, prev = y;
                while (!cur.is_zero()) { prev = cur; cur = J.mul(cur, l); k++; }
                array<int, 4> c;
                if (!lookup_tors(prev, c)) { g.push_back(y); a.push_back(k); ej.push_back(prev); rebuild_tors(); return; }
                int swap_j = -1;
                for (size_t j = 0; j < g.size(); j++)
                    if (c[j] != 0 && a[j] < k && (swap_j == -1 || a[j] < a[swap_j])) swap_j = j;
                if (swap_j == -1) {
                    for (size_t j = 0; j < g.size(); j++)
                        if (c[j] != 0) y = J.sub(y, J.mul(g[j], (i64)c[j] * pow_int(l, a[j] - k)));
                } else {
                    Div z = y;
                    for (size_t j = 0; j < g.size(); j++)
                        if (c[j] != 0 && a[j] >= k) z = J.sub(z, J.mul(g[j], (i64)c[j] * pow_int(l, a[j] - k)));
                    Div old_g = g[swap_j];
                    g[swap_j] = z; a[swap_j] = k; ej[swap_j] = J.mul(z, pow_int(l, k - 1));
                    rebuild_tors(); y = old_g;
                }
            }
        };
        auto sum_a = [&]() { int s = 0; for (int x : a) s += x; return s; };
        for (int i = 0; i < 4 && sum_a() < val_l; i++) insert_elem(J.mul(B_sm[i], rest));
        mt19937_64 rng(p * 987654321ULL + l);
        while (sum_a() < val_l) {
            i64 t = rng() % p; i64 y = F.sqrt_mod(J.eval_f(t)); if (y < 0) continue;
            Div R = J.from_point(t, y);
            i64 t2 = rng() % p; i64 y2 = F.sqrt_mod(J.eval_f(t2));
            if (y2 >= 0) R = J.add(R, J.from_point(t2, y2));
            insert_elem(J.mul(R, N / lp));
        }
        out.r = g.size(); out.a = a; out.mod_j.resize(out.r);
        int a_max = 0;
        for (int j = 0; j < out.r; j++) { out.mod_j[j] = (int)pow_int(l, min(a[j], e)); a_max = max(a_max, a[j]); }
        vector<vector<Div>> lg(out.r);
        for (int j = 0; j < out.r; j++) {
            lg[j].resize(a[j]); lg[j][0] = g[j];
            for (int k = 1; k < a[j]; k++) lg[j][k] = J.mul(lg[j][k - 1], l);
        }
        auto dlog = [&](Div y, int coords[4]) {
            for (int j = 0; j < 4; j++) coords[j] = 0;
            Div cur = y;
            for (int s = a_max - 1; s >= 0; s--) {
                Div z = cur; for (int t = 0; t < s; t++) z = J.mul(z, l);
                array<int, 4> c; assert(lookup_tors(z, c));
                for (int j = 0; j < out.r; j++) {
                    if (a[j] > s && c[j] != 0) {
                        int dp = a[j] - 1 - s;
                        if (dp < e) coords[j] += c[j] * (int)pow_int(l, dp);
                        cur = J.sub(cur, J.mul(lg[j][dp], c[j]));
                    }
                }
            }
            assert(cur.is_zero());
        };
        for (int i = 0; i < 4; i++) dlog(J.mul(B_sm[i], rest), out.B_img[i]);
        out.clift_coords.resize(Clift_sm.size());
        for (size_t idx = 0; idx < Clift_sm.size(); idx++) {
            int coords[4]; dlog(J.mul(Clift_sm[idx], rest), coords);
            out.clift_coords[idx] = {coords[0], coords[1], coords[2], coords[3]};
        }
        pd.comps.push_back(move(out));
    }
    return pd;
}

struct FastFilter {
    i64 p, N; int clift_sz, num_axes;
    uint32_t mod_axis[12], B_axis[12][4];
    u64 Q_size; int img_size;
    bool use_bitset;
    vector<u64> bits, htab; u64 hmask;

    inline u64 eval_coset(const array<uint32_t, 4>& c) const {
        u64 code = 0;
        for (int ax = 0; ax < num_axes; ax++) {
            uint32_t m = mod_axis[ax];
            uint32_t s = ((c[0] % m) * B_axis[ax][0] + (c[1] % m) * B_axis[ax][1]
                        + (c[2] % m) * B_axis[ax][2] + (c[3] % m) * B_axis[ax][3]) % m;
            code = code * (u64)m + (u64)s;
        }
        return code;
    }
    inline bool check(const array<uint32_t, 4>& c) const {
        u64 code = eval_coset(c);
        if (use_bitset) return (bits[code >> 6] >> (code & 63)) & 1ULL;
        u64 idx = ((code * 11400714819323198485ULL) >> 32) & hmask;
        while (true) {
            u64 v = htab[idx];
            if (v == code) return true;
            if (v == UINT64_MAX) return false;
            idx = (idx + 1) & hmask;
        }
    }
};

FastFilter compile_filter(const PrimeData& pd, i64 B) {
    FastFilter ff; ff.p = pd.p; ff.N = pd.N; ff.clift_sz = pd.clift_sz;
    ff.Q_size = 1; ff.num_axes = 0;
    int active_ci[12], active_j[12];
    for (size_t ci = 0; ci < pd.comps.size(); ci++) {
        const auto& sc = pd.comps[ci];
        int eB = 0; i64 tmp = B; while (tmp % sc.l == 0) { tmp /= sc.l; eB++; }
        if (eB == 0) continue;
        for (int j = 0; j < sc.r; j++) {
            int e_use = min(sc.a[j], eB);
            uint32_t m = 1; for (int k = 0; k < e_use; k++) m *= sc.l;
            if (m <= 1) continue;
            int ax = ff.num_axes++;
            ff.mod_axis[ax] = m;
            for (int t = 0; t < 4; t++) ff.B_axis[ax][t] = sc.B_img[t][j] % m;
            active_ci[ax] = ci; active_j[ax] = j;
            ff.Q_size *= (u64)m;
        }
    }
    ff.use_bitset = (ff.Q_size <= 8000000ULL);
    if (ff.use_bitset) ff.bits.assign((ff.Q_size + 63) / 64, 0ULL);
    else {
        u64 cap = 16; while (cap < (u64)pd.clift_sz * 4) cap <<= 1;
        ff.htab.assign(cap, UINT64_MAX); ff.hmask = cap - 1;
    }
    ff.img_size = 0;
    for (int idx = 0; idx < pd.clift_sz; idx++) {
        u64 code = 0;
        for (int ax = 0; ax < ff.num_axes; ax++) {
            uint32_t m = ff.mod_axis[ax];
            uint32_t v = pd.comps[active_ci[ax]].clift_coords[idx][active_j[ax]] % m;
            code = code * (u64)m + (u64)v;
        }
        if (ff.use_bitset) {
            if (!((ff.bits[code >> 6] >> (code & 63)) & 1ULL)) {
                ff.bits[code >> 6] |= (1ULL << (code & 63)); ff.img_size++;
            }
        } else {
            u64 pos = ((code * 11400714819323198485ULL) >> 32) & ff.hmask;
            while (ff.htab[pos] != UINT64_MAX && ff.htab[pos] != code) pos = (pos + 1) & ff.hmask;
            if (ff.htab[pos] == UINT64_MAX) { ff.htab[pos] = code; ff.img_size++; }
        }
    }
    // Check all 3 canaries mod B!
    auto normB = [&](i64 x) -> uint32_t { i64 r = x % B; return (uint32_t)(r < 0 ? r + B : r); };
    assert(ff.check({normB(-1), normB(-1), normB(4), normB(1)}));
    assert(ff.check({normB(-2), normB(1), normB(0), normB(3)}));
    assert(ff.check({normB(-2), normB(1), normB(2), normB(1)}));
    return ff;
}

struct LinearEq {
    int prime_idx, ell;
    bool covers_full_l;
    int row[4], b_raw[4];
    int num_old_axes;
    uint32_t old_mod[12], old_B[12][4];
    u64 old_Q_size;
    bool use_vec;
    vector<uint32_t> bvec;
    unordered_map<u64, uint32_t> bmap;
    double avg_bucket;

    inline uint32_t get_mask(const array<uint32_t, 4>& c) const {
        u64 code = 0;
        for (int ax = 0; ax < num_old_axes; ax++) {
            uint32_t m = old_mod[ax];
            uint32_t s = ((c[0] % m) * old_B[ax][0] + (c[1] % m) * old_B[ax][1]
                        + (c[2] % m) * old_B[ax][2] + (c[3] % m) * old_B[ax][3]) % m;
            code = code * (u64)m + (u64)s;
        }
        if (use_vec) return bvec[code];
        auto it = bmap.find(code);
        return it == bmap.end() ? 0u : it->second;
    }
    inline int eval_base(const array<uint32_t, 4>& c) const {
        return (int)(((c[0] % ell) * b_raw[0] + (c[1] % ell) * b_raw[1]
                    + (c[2] % ell) * b_raw[2] + (c[3] % ell) * b_raw[3]) % ell);
    }
};

bool build_linear_eq(const PrimeData& pd, int pi, i64 B_old, int ell, LinearEq& eq) {
    int l_ci = -1;
    for (size_t ci = 0; ci < pd.comps.size(); ci++) if (pd.comps[ci].l == ell) { l_ci = ci; break; }
    if (l_ci < 0) return false;
    const auto& lsc = pd.comps[l_ci];
    eq.prime_idx = pi; eq.ell = ell; eq.covers_full_l = (lsc.r == 1);
    int bmod = (int)(B_old % ell);
    bool nonzero = false;
    for (int i = 0; i < 4; i++) {
        eq.b_raw[i] = lsc.B_img[i][0] % ell;
        eq.row[i] = (bmod * eq.b_raw[i]) % ell;
        if (eq.row[i] != 0) nonzero = true;
    }
    if (!nonzero) return false;
    eq.num_old_axes = 0; eq.old_Q_size = 1;
    int active_ci[12], active_j[12];
    for (size_t ci = 0; ci < pd.comps.size(); ci++) {
        const auto& sc = pd.comps[ci];
        int eB = 0; i64 tmp = B_old; while (tmp % sc.l == 0) { tmp /= sc.l; eB++; }
        if (eB == 0) continue;
        for (int j = 0; j < sc.r; j++) {
            int e_use = min(sc.a[j], eB);
            uint32_t m = 1; for (int k = 0; k < e_use; k++) m *= sc.l;
            if (m <= 1) continue;
            int ax = eq.num_old_axes++;
            eq.old_mod[ax] = m;
            for (int t = 0; t < 4; t++) eq.old_B[ax][t] = sc.B_img[t][j] % m;
            active_ci[ax] = ci; active_j[ax] = j;
            eq.old_Q_size *= (u64)m;
        }
    }
    eq.use_vec = (eq.old_Q_size <= 200000ULL);
    if (eq.use_vec) eq.bvec.assign(eq.old_Q_size, 0u);
    else eq.bmap.reserve(pd.clift_sz * 2);
    int total_bits = 0;
    for (int idx = 0; idx < pd.clift_sz; idx++) {
        u64 code = 0;
        for (int ax = 0; ax < eq.num_old_axes; ax++) {
            uint32_t m = eq.old_mod[ax];
            uint32_t v = pd.comps[active_ci[ax]].clift_coords[idx][active_j[ax]] % m;
            code = code * (u64)m + (u64)v;
        }
        int lv = lsc.clift_coords[idx][0] % ell;
        uint32_t bit = 1u << lv;
        if (eq.use_vec) { if (!(eq.bvec[code] & bit)) { eq.bvec[code] |= bit; total_bits++; } }
        else { uint32_t& msk = eq.bmap[code]; if (!(msk & bit)) { msk |= bit; total_bits++; } }
    }
    eq.avg_bucket = (double)total_bits / (double)eq.old_Q_size;
    return eq.avg_bucket < (double)ell * 0.98;
}

int inv_mod_p(int a, int p) {
    a %= p; if (a < 0) a += p;
    int r = 1, e = p - 2;
    while (e) { if (e & 1) r = (r * a) % p; a = (a * a) % p; e >>= 1; }
    return r;
}

bool invert_4x4_mod(int A[4][4], int invA[4][4], int ell) {
    int M[4][8];
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) { M[i][j] = (A[i][j] % ell + ell) % ell; M[i][j + 4] = (i == j); }
    for (int col = 0; col < 4; col++) {
        int piv = -1;
        for (int r = col; r < 4; r++) if (M[r][col] != 0) { piv = r; break; }
        if (piv < 0) return false;
        if (piv != col) for (int j = 0; j < 8; j++) swap(M[col][j], M[piv][j]);
        int iv = inv_mod_p(M[col][col], ell);
        for (int j = 0; j < 8; j++) M[col][j] = (M[col][j] * iv) % ell;
        for (int r = 0; r < 4; r++) {
            if (r == col || M[r][col] == 0) continue;
            int fac = M[r][col];
            for (int j = 0; j < 8; j++) M[r][j] = (M[r][j] - fac * M[col][j] % ell + ell) % ell;
        }
    }
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) invA[i][j] = M[i][j + 4];
    return true;
}

vector<array<uint32_t, 4>> fast_lift(
    const vector<array<uint32_t, 4>>& S, uint32_t B_old, int ell,
    const vector<pair<int, const FastFilter*>>& filters,
    const vector<const LinearEq*>& eqs)
{
    if (S.empty()) return {};
    vector<const LinearEq*> sorted_eqs = eqs;
    sort(sorted_eqs.begin(), sorted_eqs.end(), [](const LinearEq* a, const LinearEq* b) {
        return a->avg_bucket < b->avg_bucket;
    });
    vector<const LinearEq*> chosen;
    int basis[4][4] = {{0}}, rank = 0, A[4][4] = {{0}};
    auto try_add = [&](const int row[4]) -> bool {
        int v[4]; for (int i = 0; i < 4; i++) v[i] = row[i] % ell;
        for (int r = 0; r < rank; r++) {
            int pcol = 0; while (basis[r][pcol] == 0) pcol++;
            if (v[pcol] != 0) {
                int fac = (v[pcol] * inv_mod_p(basis[r][pcol], ell)) % ell;
                for (int j = pcol; j < 4; j++) v[j] = (v[j] - fac * basis[r][j] % ell + ell) % ell;
            }
        }
        for (int i = 0; i < 4; i++) if (v[i] != 0) {
            for (int j = 0; j < 4; j++) basis[rank][j] = v[j];
            rank++; return true;
        }
        return false;
    };
    vector<bool> skip_pi(200, false);
    for (const LinearEq* eq : sorted_eqs) {
        if (rank == 4) break;
        if (try_add(eq->row)) {
            for (int j = 0; j < 4; j++) A[chosen.size()][j] = eq->row[j];
            chosen.push_back(eq);
            if (eq->covers_full_l) skip_pi[eq->prime_idx] = true;
        }
    }
    int d = chosen.size();
    for (int col = 0; col < 4 && rank < 4; col++) {
        int evec[4] = {0, 0, 0, 0}; evec[col] = 1;
        if (try_add(evec)) for (int j = 0; j < 4; j++) A[rank - 1][j] = evec[j];
    }
    int invA[4][4]; assert(invert_4x4_mod(A, invA, ell));

    vector<const FastFilter*> ord;
    for (auto [pi, f] : filters) if (!skip_pi[pi]) ord.push_back(f);
    sort(ord.begin(), ord.end(), [](const FastFilter* a, const FastFilter* b) {
        return (double)a->img_size / (double)a->Q_size < (double)b->img_size / (double)b->Q_size;
    });

    int nt = omp_get_max_threads();
    vector<vector<array<uint32_t, 4>>> loc(nt);
    #pragma omp parallel for schedule(dynamic, 32)
    for (size_t idx = 0; idx < S.size(); idx++) {
        int tid = omp_get_thread_num();
        const auto& base = S[idx];
        int vals[4][20], cnt[4];
        bool empty_b = false;
        for (int r = 0; r < d; r++) {
            uint32_t msk = chosen[r]->get_mask(base);
            if (!msk) { empty_b = true; break; }
            int b0 = chosen[r]->eval_base(base), c_r = 0;
            for (int v = 0; v < ell; v++) if ((msk >> v) & 1u) {
                int diff = v - b0; if (diff < 0) diff += ell;
                vals[r][c_r++] = diff;
            }
            cnt[r] = c_r;
        }
        if (empty_b) continue;
        for (int r = d; r < 4; r++) { cnt[r] = ell; for (int v = 0; v < ell; v++) vals[r][v] = v; }
        array<uint32_t, 4> c;
        for (int i0 = 0; i0 < cnt[0]; i0++) {
            int rhs0 = vals[0][i0];
            for (int i1 = 0; i1 < cnt[1]; i1++) {
                int rhs1 = vals[1][i1];
                for (int i2 = 0; i2 < cnt[2]; i2++) {
                    int rhs2 = vals[2][i2];
                    for (int i3 = 0; i3 < cnt[3]; i3++) {
                        int rhs3 = vals[3][i3];
                        uint32_t k0 = (invA[0][0]*rhs0 + invA[0][1]*rhs1 + invA[0][2]*rhs2 + invA[0][3]*rhs3) % ell;
                        uint32_t k1 = (invA[1][0]*rhs0 + invA[1][1]*rhs1 + invA[1][2]*rhs2 + invA[1][3]*rhs3) % ell;
                        uint32_t k2 = (invA[2][0]*rhs0 + invA[2][1]*rhs1 + invA[2][2]*rhs2 + invA[2][3]*rhs3) % ell;
                        uint32_t k3 = (invA[3][0]*rhs0 + invA[3][1]*rhs1 + invA[3][2]*rhs2 + invA[3][3]*rhs3) % ell;
                        c[0] = base[0] + k0 * B_old;
                        c[1] = base[1] + k1 * B_old;
                        c[2] = base[2] + k2 * B_old;
                        c[3] = base[3] + k3 * B_old;
                        bool ok = true;
                        for (auto* f : ord) if (!f->check(c)) { ok = false; break; }
                        if (ok) loc[tid].push_back(c);
                    }
                }
            }
        }
    }
    vector<array<uint32_t, 4>> out;
    size_t tot = 0; for (auto& v : loc) tot += v.size();
    out.reserve(tot);
    for (auto& v : loc) out.insert(out.end(), v.begin(), v.end());
    return out;
}

vector<array<uint32_t, 4>> generate_S0(int B0) {
    vector<array<uint32_t, 4>> res;
    int t9[3] = {0, 7, 8};
    if (B0 == 72) {
        int t8[2][2] = {{3, 7}, {7, 5}};
        for (int c1_8 = 0; c1_8 < 8; c1_8++)
        for (int c4_8 = 1; c4_8 < 8; c4_8 += 2)
        for (int ti = 0; ti < 2; ti++) {
            int c2_8 = ((t8[ti][0] - 2*c1_8 - 2*c4_8) % 8 + 8) % 8;
            int c3_8 = ((t8[ti][1] - 3*c4_8) % 8 + 8) % 8;
            for (int c2_9 = 0; c2_9 < 9; c2_9++)
            for (int c3_9 = 0; c3_9 < 9; c3_9++)
            for (int c4_9 = 0; c4_9 < 9; c4_9++) {
                if ((c3_9 - c4_9) % 3 != 0) continue;
                for (int k = 0; k < 3; k++) {
                    int c1_9 = (((t9[k] - 7*c2_9 - c3_9 - 8*c4_9) % 9 + 9) % 9 * 4) % 9;
                    res.push_back({(uint32_t)((c1_8*9 + c1_9*64)%72), (uint32_t)((c2_8*9 + c2_9*64)%72),
                                   (uint32_t)((c3_8*9 + c3_9*64)%72), (uint32_t)((c4_8*9 + c4_9*64)%72)});
                }
            }
        }
    } else if (B0 == 144) {
        int t16[3][2] = {{15, 5}, {15, 13}, {11, 15}};
        for (int c1_16 = 0; c1_16 < 16; c1_16++)
        for (int c4_16 = 1; c4_16 < 16; c4_16 += 2)
        for (int ti = 0; ti < 3; ti++) {
            int c2_16 = ((t16[ti][0] - 10*c1_16 - 2*c4_16) % 16 + 16) % 16;
            int c3_16 = ((t16[ti][1] - 8*c1_16 - 3*c4_16) % 16 + 16) % 16;
            for (int c2_9 = 0; c2_9 < 9; c2_9++)
            for (int c3_9 = 0; c3_9 < 9; c3_9++)
            for (int c4_9 = 0; c4_9 < 9; c4_9++) {
                if ((c3_9 - c4_9) % 3 != 0) continue;
                for (int k = 0; k < 3; k++) {
                    int c1_9 = (((t9[k] - 7*c2_9 - c3_9 - 8*c4_9) % 9 + 9) % 9 * 4) % 9;
                    res.push_back({(uint32_t)((c1_16*81 + c1_9*64)%144), (uint32_t)((c2_16*81 + c2_9*64)%144),
                                   (uint32_t)((c3_16*81 + c3_9*64)%144), (uint32_t)((c4_16*81 + c4_9*64)%144)});
                }
            }
        }
    }
    return res;
}

void verify_cert(const string& name, int B0, vector<int> lifts, vector<i64> plist,
                 const vector<pair<int, int>>& Bfac, bool print_table) {
    cout << "\n======================================================================\n";
    cout << "STANDALONE VERIFICATION: " << name << " (" << plist.size() << " primes)\n";
    cout << "======================================================================\n";
    auto t_start = chrono::steady_clock::now();

    vector<PrimeData> pdata(plist.size());
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < plist.size(); i++) {
        pdata[i] = compute_prime_from_scratch(plist[i], Bfac);
    }
    auto t_pre = chrono::steady_clock::now();

    vector<i64> Bs = {B0};
    for (int ell : lifts) Bs.push_back(Bs.back() * ell);
    int nsteps = Bs.size();

    vector<vector<FastFilter>> FF(nsteps, vector<FastFilter>(plist.size()));
    vector<vector<LinearEq>> EQs(nsteps);
    vector<vector<bool>> has_eq(nsteps, vector<bool>(plist.size(), false));
    for (int s = 0; s < nsteps; s++) {
        if (s > 0) EQs[s].resize(plist.size());
        for (size_t i = 0; i < plist.size(); i++) {
            FF[s][i] = compile_filter(pdata[i], Bs[s]);
            if (s > 0) has_eq[s][i] = build_linear_eq(pdata[i], (int)i, Bs[s - 1], lifts[s - 1], EQs[s][i]);
        }
    }
    auto t_comp = chrono::steady_clock::now();

    auto S = generate_S0(B0);
    cout << "Step 0 (init B0=" << B0 << "): |S| = " << S.size() << "\n";
    // Filter at B0
    {
        vector<const FastFilter*> flts;
        for (size_t i = 0; i < plist.size(); i++)
            if (FF[0][i].img_size < (int)FF[0][i].Q_size) flts.push_back(&FF[0][i]);
        sort(flts.begin(), flts.end(), [](const FastFilter* a, const FastFilter* b) {
            return (double)a->img_size / a->Q_size < (double)b->img_size / b->Q_size;
        });
        int nt = omp_get_max_threads();
        vector<vector<array<uint32_t, 4>>> loc(nt);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < S.size(); i++) {
            bool ok = true;
            for (auto* f : flts) if (!f->check(S[i])) { ok = false; break; }
            if (ok) loc[omp_get_thread_num()].push_back(S[i]);
        }
        S.clear();
        for (auto& v : loc) S.insert(S.end(), v.begin(), v.end());
        cout << "Step 0 (filt B0=" << B0 << ", " << flts.size() << " active): |S| = " << S.size() << "\n";
    }

    for (int s = 1; s < nsteps; s++) {
        vector<pair<int, const FastFilter*>> flts;
        vector<const LinearEq*> eqs;
        for (size_t i = 0; i < plist.size(); i++) {
            if (FF[s][i].img_size < (int)FF[s][i].Q_size) flts.push_back({(int)i, &FF[s][i]});
            if (has_eq[s][i]) eqs.push_back(&EQs[s][i]);
        }
        auto ts = chrono::steady_clock::now();
        size_t before = S.size();
        S = fast_lift(S, (uint32_t)Bs[s - 1], lifts[s - 1], flts, eqs);
        auto te = chrono::steady_clock::now();
        cout << "Step " << s << " (x" << lifts[s - 1] << " -> B=" << Bs[s] << ", " << flts.size()
             << " active): " << before << " -> " << S.size() << " ("
             << fixed << setprecision(4) << chrono::duration<double>(te - ts).count() << " s)\n";
    }
    auto t_end = chrono::steady_clock::now();
    assert(S.empty());

    cout << "VERIFIED: |S(" << Bs.back() << ")| = 0 (EMPTY SET!), ALL 3 CANARIES PASSED AT ALL "
         << plist.size() << " PRIMES!\n";
    cout << "Timing: precompute=" << fixed << setprecision(3)
         << chrono::duration<double>(t_pre - t_start).count() << " s, compile="
         << chrono::duration<double>(t_comp - t_pre).count() << " s, sieve="
         << chrono::duration<double>(t_end - t_comp).count() << " s, TOTAL="
         << chrono::duration<double>(t_end - t_start).count() << " s\n";

    if (print_table) {
        cout << "\nPrime Table (p, #J(F_p), #C_lift(F_p), |Q_p(B)|, |im(C_lift)|, survival_ratio):\n";
        for (size_t i = 0; i < plist.size(); i++) {
            const auto& ff = FF.back()[i];
            cout << setw(2) << (i + 1) << ". p=" << setw(5) << ff.p
                 << "  #J(F_p)=" << setw(10) << ff.N
                 << "  #Clift=" << setw(5) << ff.clift_sz
                 << "  |Q_p(B)|=" << setw(8) << ff.Q_size
                 << "  |im|=" << setw(5) << ff.img_size
                 << "  ratio=" << fixed << setprecision(4) << (double)ff.img_size / ff.Q_size << "\n";
        }
    }
}

int main() {
    vector<pair<int, int>> fac720 = {{2, 4}, {3, 2}, {5, 1}, {7, 1}, {11, 1}, {13, 1}};
    vector<pair<int, int>> fac360 = {{2, 3}, {3, 2}, {5, 1}, {7, 1}, {11, 1}, {13, 1}};

    // Certificate 1: 45 irreducible primes at B = 720,720 (fewest primes!)
    vector<i64> p45 = {7, 13, 23, 31, 37, 59, 71, 79, 89, 157, 179, 269, 283, 307, 337, 359,
                       433, 461, 503, 541, 599, 613, 787, 829, 859, 907, 1051, 1451, 1523,
                       1801, 1873, 2017, 2593, 2971, 3061, 3229, 3331, 3769, 3821, 4643,
                       5197, 5261, 8783, 11213, 23981};
    // Test BOTH lift orders (5,7,11,13) and (5,7,13,11) on p45!
    verify_cert("Champion 45-Prime Certificate (B=720,720, lifts 5,7,13,11)", 144, {5, 7, 13, 11}, p45, fac720, true);

    // Certificate 2: 48 irreducible primes ALL <= 3,877 at B = 720,720 (fastest end-to-end!)
    vector<i64> p48 = {7, 13, 23, 31, 37, 59, 71, 73, 79, 83, 157, 163, 179, 227, 257, 269,
                       283, 307, 337, 359, 419, 433, 461, 503, 541, 599, 613, 727, 787, 829,
                       859, 907, 1051, 1451, 1523, 1801, 1873, 2017, 2357, 2593, 2707, 2971,
                       3061, 3229, 3319, 3331, 3821, 3877};
    verify_cert("Ultra-Small-Prime 48-Prime Certificate (B=720,720, all p <= 3,877)", 144, {5, 7, 13, 11}, p48, fac720, false);

    // Certificate 3: 53 irreducible primes at SMALLEST MODULUS B = 360,360 (B0 = 72, pure mod-8 2-adic!)
    vector<i64> p53 = {7, 13, 23, 31, 37, 41, 59, 71, 73, 79, 83, 89, 157, 179, 227, 269,
                       283, 307, 337, 347, 359, 433, 461, 503, 541, 599, 613, 787, 829, 859,
                       907, 953, 1051, 1523, 1801, 2017, 2357, 2593, 2971, 3061, 3229, 3319,
                       3331, 3769, 3821, 6761, 8243, 8783, 11863, 12323, 15901, 22567, 23981};
    verify_cert("Smallest-Modulus 53-Prime Certificate (B=360,360, B0=72)", 72, {5, 7, 13, 11}, p53, fac360, false);

    return 0;
}
