#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <set>
#include <queue>
#include <array>
#include <map>
#include <chrono>
#include <iomanip>
#include <atomic>
#include <cassert>
#include <omp.h>

using namespace std;
using i64 = int64_t;
using u64 = uint64_t;

static const i64 F_COEFFS[7] = {1296, 192, 0, -600, 0, 192, 9};
static const i64 R_VAL = 12;

inline i64 modp(i64 x, i64 p) { x %= p; return x < 0 ? x + p : x; }
inline i64 powmod(i64 a, i64 e, i64 p) {
    i64 r = 1; a = modp(a, p);
    while (e > 0) { if (e & 1) r = (__int128)r * a % p; a = (__int128)a * a % p; e >>= 1; }
    return r;
}
inline i64 invmod(i64 a, i64 p) { return powmod(a, p - 2, p); }
inline i64 gcd64(i64 a, i64 b) { while (b) { i64 t = a % b; a = b; b = t; } return a; }

i64 egcd(i64 a, i64 b, i64 &x, i64 &y) {
    if (b == 0) { x = 1; y = 0; return a; }
    i64 x1, y1, g = egcd(b, a % b, x1, y1);
    x = y1; y = x1 - (a / b) * y1;
    return g;
}
i64 invmod_general(i64 a, i64 m) {
    i64 x, y, g = egcd(modp(a, m), m, x, y);
    assert(g == 1);
    return modp(x, m);
}

// =========================================================================
// Genus-2 Cantor arithmetic over F_p
// =========================================================================
struct Poly {
    int deg; i64 c[14];
    Poly() : deg(-1) {}
    void trim(i64 p) { for (int i = 0; i <= deg; ++i) c[i] = modp(c[i], p); while (deg >= 0 && c[deg] == 0) --deg; }
    static Poly zero() { return Poly(); }
    static Poly constant(i64 v, i64 p) { Poly r; v = modp(v, p); if (v != 0) { r.deg = 0; r.c[0] = v; } return r; }
};
static Poly poly_add(const Poly& a, const Poly& b, i64 p) { Poly r; r.deg = max(a.deg, b.deg); for (int i = 0; i <= r.deg; ++i) r.c[i] = ((i <= a.deg ? a.c[i] : 0) + (i <= b.deg ? b.c[i] : 0)) % p; r.trim(p); return r; }
static Poly poly_sub(const Poly& a, const Poly& b, i64 p) { Poly r; r.deg = max(a.deg, b.deg); for (int i = 0; i <= r.deg; ++i) r.c[i] = modp((i <= a.deg ? a.c[i] : 0) - (i <= b.deg ? b.c[i] : 0), p); r.trim(p); return r; }
static Poly poly_neg(const Poly& a, i64 p) { Poly r; r.deg = a.deg; for (int i = 0; i <= r.deg; ++i) r.c[i] = (a.c[i] == 0) ? 0 : (p - a.c[i]); return r; }
static Poly poly_mul(const Poly& a, const Poly& b, i64 p) {
    Poly r; if (a.deg < 0 || b.deg < 0) return r;
    r.deg = a.deg + b.deg; for (int i = 0; i <= r.deg; ++i) r.c[i] = 0;
    for (int i = 0; i <= a.deg; ++i) if (a.c[i]) for (int j = 0; j <= b.deg; ++j) r.c[i+j] = (r.c[i+j] + (__int128)a.c[i]*b.c[j]) % p;
    r.trim(p); return r;
}
static void poly_divmod(const Poly& a, const Poly& b, i64 p, Poly& q, Poly& rem) {
    rem = a; q = Poly::zero(); if (rem.deg < b.deg) return;
    i64 inv_lb = invmod(b.c[b.deg], p); q.deg = rem.deg - b.deg;
    for (int i = 0; i <= q.deg; ++i) q.c[i] = 0;
    for (int i = rem.deg; i >= b.deg; --i) {
        i64 ci = modp(rem.c[i], p);
        if (ci != 0) {
            i64 fac = ((__int128)ci * inv_lb) % p; q.c[i - b.deg] = fac;
            for (int j = 0; j <= b.deg; ++j) rem.c[i - b.deg + j] = modp(rem.c[i - b.deg + j] - (__int128)fac * b.c[j], p);
        }
    }
    q.trim(p); rem.trim(p);
}
static Poly poly_mod(const Poly& a, const Poly& b, i64 p) { Poly q, r; poly_divmod(a, b, p, q, r); return r; }
static Poly poly_monic(const Poly& a, i64 p) { Poly r = a; r.trim(p); if (r.deg < 0) return r; i64 inv = invmod(r.c[r.deg], p); for (int i = 0; i <= r.deg; ++i) r.c[i] = ((__int128)r.c[i] * inv) % p; return r; }
static void poly_xgcd(const Poly& a, const Poly& b, i64 p, Poly& g, Poly& s, Poly& t) {
    Poly r0 = a, r1 = b; r0.trim(p); r1.trim(p);
    Poly s0 = Poly::constant(1, p), s1 = Poly::zero(), t0 = Poly::zero(), t1 = Poly::constant(1, p);
    while (r1.deg >= 0) {
        Poly q, r2; poly_divmod(r0, r1, p, q, r2);
        Poly s2 = poly_sub(s0, poly_mul(q, s1, p), p);
        Poly t2 = poly_sub(t0, poly_mul(q, t1, p), p);
        r0 = r1; r1 = r2; s0 = s1; s1 = s2; t0 = t1; t1 = t2;
    }
    if (r0.deg < 0) { g = s = t = Poly::zero(); return; }
    i64 inv = invmod(r0.c[r0.deg], p); g = r0; s = s0; t = t0;
    for (int i = 0; i <= g.deg; ++i) g.c[i] = ((__int128)g.c[i] * inv) % p;
    for (int i = 0; i <= s.deg; ++i) s.c[i] = ((__int128)s.c[i] * inv) % p;
    for (int i = 0; i <= t.deg; ++i) t.c[i] = ((__int128)t.c[i] * inv) % p;
    g.trim(p); s.trim(p); t.trim(p);
}

struct Div {
    int du; i64 u0, u1, v0, v1; int n;
    bool operator==(const Div& o) const { return du == o.du && n == o.n && u0 == o.u0 && u1 == o.u1 && v0 == o.v0 && v1 == o.v1; }
    bool operator!=(const Div& o) const { return !(*this == o); }
};
struct DivHash {
    size_t operator()(const Div& d) const noexcept {
        u64 h = (u64)d.du * 31ULL + (u64)d.n;
        h = h * 1000003ULL + (u64)d.u0; h = h * 1000003ULL + (u64)d.u1;
        h = h * 1000003ULL + (u64)d.v0; h = h * 1000003ULL + (u64)d.v1;
        h ^= (h >> 33); h *= 0xff51afd7ed558ccdULL; h ^= (h >> 33);
        return (size_t)h;
    }
};

struct JacFp {
    i64 p, c;
    Poly F, Vp, Vm;
    Div zero;
    JacFp(i64 p_) : p(p_), c(3 % p_) {
        F.deg = 6; for (int i = 0; i <= 6; ++i) F.c[i] = modp(F_COEFFS[i], p); F.trim(p);
        i64 inv2c = invmod(2 * c, p);
        i64 a2 = (F.c[5] * inv2c) % p;
        i64 a1 = (modp(F.c[4] - (__int128)a2 * a2 % p, p) * inv2c) % p;
        i64 a0 = (modp(F.c[3] - 2 * ((__int128)a2 * a1 % p), p) * inv2c) % p;
        Vp.deg = 3; Vp.c[0] = a0; Vp.c[1] = a1; Vp.c[2] = a2; Vp.c[3] = c; Vp.trim(p);
        Vm = poly_neg(Vp, p); zero = {0, 0, 0, 0, 0, 1};
    }
    i64 evalF(i64 x) const {
        i64 r = 0; for (int i = 6; i >= 0; --i) r = ((__int128)r * x + F.c[i]) % p; return r;
    }
    bool is_sq_or_zero(i64 x) const {
        x = modp(x, p); if (x == 0) return true;
        return powmod(x, (p - 1) / 2, p) == 1;
    }
    bool erdos_pt_passes(i64 t, i64 y) const {
        i64 t2 = (t * t) % p, t3 = (t2 * t) % p, t5 = (t3 * t2) % p;
        i64 den = modp(2 * (t5 - R_VAL), p);
        i64 num0 = modp(5 * (t3 - R_VAL), p);
        if (den != 0) {
            i64 x2 = (modp(num0 + y, p) * invmod(den, p)) % p;
            return is_sq_or_zero(x2);
        } else {
            if (modp(num0 + y, p) != 0) return false;
            // Exact L'Hopital / algebraic cancellation:
            // (t^5 - R) v^4 - 5(t^3 - R) v^2 + 4(t - R) = 0
            // When t^5 == R and y == -5(t^3 - R), v^2 = 4(t - R) / (5(t^3 - R)) = 8(t - R) / (5(t^3 - R) - y).
            i64 den2 = modp(5 * (t3 - R_VAL), p);
            assert(den2 != 0);
            i64 num2 = modp(4 * (t - R_VAL), p);
            i64 x2 = (num2 * invmod(den2, p)) % p;
            return is_sq_or_zero(x2);
        }
    }
    static Div from_poly(const Poly& u, const Poly& v, int n) {
        return {u.deg, (u.deg >= 1) ? u.c[0] : 0, (u.deg >= 2) ? u.c[1] : 0, (v.deg >= 0) ? v.c[0] : 0, (v.deg >= 1) ? v.c[1] : 0, n};
    }
    static void to_poly(const Div& d, Poly& u, Poly& v) {
        u = Poly::zero(); u.deg = d.du;
        if (d.du == 0) u.c[0] = 1; else if (d.du == 1) { u.c[0] = d.u0; u.c[1] = 1; } else { u.c[0] = d.u0; u.c[1] = d.u1; u.c[2] = 1; }
        v = Poly::zero();
        if (d.du == 2) { if (d.v1 != 0) { v.deg = 1; v.c[0] = d.v0; v.c[1] = d.v1; } else if (d.v0 != 0) { v.deg = 0; v.c[0] = d.v0; } }
        else if (d.du == 1 && d.v0 != 0) { v.deg = 0; v.c[0] = d.v0; }
    }
    Div reduce(Poly u, Poly v, int n) const {
        u = poly_monic(u, p); v = poly_mod(v, u, p); int du = u.deg;
        if (du == 4) {
            Poly u_new, rem; poly_divmod(poly_sub(F, poly_mul(v, v, p), p), u, p, u_new, rem);
            u_new = poly_monic(u_new, p); int du_new = u_new.deg;
            Poly v_new = poly_mod(poly_neg(v, p), u_new, p);
            n = (v.deg == 3 && v.c[3] == c) ? (n + du - 3) : (n + 3 - du_new);
            u = u_new; v = v_new; du = du_new;
        }
        if (du == 3) {
            Poly vt = poly_sub(Vp, poly_mod(poly_sub(Vp, v, p), u, p), p);
            Poly u_new, rem; poly_divmod(poly_sub(F, poly_mul(vt, vt, p), p), u, p, u_new, rem);
            u_new = poly_monic(u_new, p);
            u = u_new; v = poly_mod(poly_neg(vt, p), u_new, p); du = u_new.deg;
        }
        while (n > 2 - du) {
            Poly vt = poly_sub(Vp, poly_mod(poly_sub(Vp, v, p), u, p), p);
            Poly u_new, rem; poly_divmod(poly_sub(F, poly_mul(vt, vt, p), p), u, p, u_new, rem);
            u_new = poly_monic(u_new, p);
            n = n + du - 3; u = u_new; v = poly_mod(poly_neg(vt, p), u_new, p); du = u_new.deg;
        }
        while (n < 0) {
            Poly vt = poly_sub(Vm, poly_mod(poly_sub(Vm, v, p), u, p), p);
            Poly u_new, rem; poly_divmod(poly_sub(F, poly_mul(vt, vt, p), p), u, p, u_new, rem);
            u_new = poly_monic(u_new, p);
            n = n + 3 - u_new.deg; u = u_new; v = poly_mod(poly_neg(vt, p), u_new, p); du = u_new.deg;
        }
        return from_poly(u, v, n);
    }
    Div neg(const Div& d) const {
        return {d.du, d.u0, d.u1, (d.v0 == 0) ? 0 : (p - d.v0), (d.v1 == 0) ? 0 : (p - d.v1), 2 - d.du - d.n};
    }
    Div add(const Div& D1, const Div& D2) const {
        if (D1 == zero) return D2;
        if (D2 == zero) return D1;
        Poly u1, v1, u2, v2; to_poly(D1, u1, v1); to_poly(D2, u2, v2);
        Poly d1, e1, e2, d, c1, c2;
        poly_xgcd(u1, u2, p, d1, e1, e2);
        poly_xgcd(d1, poly_add(v1, v2, p), p, d, c1, c2);
        Poly s1 = poly_mul(c1, e1, p), s2 = poly_mul(c1, e2, p), s3 = c2;
        Poly u1d, u2d, r1, r2;
        poly_divmod(u1, d, p, u1d, r1); poly_divmod(u2, d, p, u2d, r2);
        Poly u = poly_mul(u1d, u2d, p);
        Poly t1 = poly_mul(poly_mul(s1, u1, p), v2, p);
        Poly t2 = poly_mul(poly_mul(s2, u2, p), v1, p);
        Poly t3 = poly_mul(s3, poly_add(poly_mul(v1, v2, p), F, p), p);
        Poly v, rem;
        poly_divmod(poly_add(poly_add(t1, t2, p), t3, p), d, p, v, rem);
        return reduce(u, poly_mod(v, u, p), D1.n + D2.n + d.deg - 1);
    }
    Div mul(i64 k, const Div& D) const {
        if (k == 0) return zero;
        if (k < 0) return mul(-k, neg(D));
        Div res = zero, base = D;
        while (k > 0) { if (k & 1) res = add(res, base); base = add(base, base); k >>= 1; }
        return res;
    }
    Div pt_minus_infp(i64 x, i64 y) const { return {1, modp(-x, p), 0, modp(y, p), 0, 0}; }
    Div infm_minus_infp() const { return {0, 0, 0, 0, 0, 0}; }
    Div infp_minus_infm() const { return {0, 0, 0, 0, 0, 2}; }
    i64 tonelli(i64 n) const {
        n = modp(n, p); if (n == 0) return 0;
        if (p % 4 == 3) return powmod(n, (p + 1) / 4, p);
        i64 q = p - 1, s = 0; while ((q & 1) == 0) { q >>= 1; ++s; }
        i64 z = 2; while (powmod(z, (p - 1) / 2, p) != p - 1) ++z;
        i64 m = s, cv = powmod(z, q, p), t = powmod(n, q, p), r = powmod(n, (q + 1) / 2, p);
        while (t != 1) {
            i64 i = 1, t2 = (t * t) % p;
            while (t2 != 1) { t2 = (t2 * t2) % p; ++i; }
            i64 b = powmod(cv, 1LL << (m - i - 1), p);
            m = i; cv = (b * b) % p; t = (t * cv) % p; r = (r * b) % p;
        }
        return r;
    }
    array<Div, 6> basis() const {
        i64 inv2 = invmod(2, p), inv8 = invmod(8, p);
        return {
            infp_minus_infm(),
            pt_minus_infp(modp(-1, p), modp(39, p)),
            pt_minus_infp(modp(1, p), modp(33, p)),
            pt_minus_infp(modp(-2, p), modp(12, p)),
            pt_minus_infp(modp(2, p), modp(60, p)),
            pt_minus_infp(modp(-inv2, p), (285LL * inv8) % p)
        };
    }
};

// =========================================================================
// Unified 2-Component Filter Master: Z/m1 x Z/m2 (m2 = 1 if cyclic!)
// =========================================================================
struct FilterMaster {
    int p;
    i64 m1, m2; // m2 | m1 | B_final
    array<i64, 6> w1, w2;
    vector<pair<i64, i64>> E_vals;
};

// Level filter that refines ONLY in component 1 (1D lift over F_ell!)
struct Level1DFilter {
    int p;
    i64 m1, m2;
    i64 step1;          // m1 / ell
    int ell;
    array<i64, 6> w1, w2;
    array<int, 6> a;    // in F_ell: B_prev * w1[i] == step1 * a[i] (mod m1)
    array<int, 6> b;    // in F_ell: a * M_inv (mod ell)
    vector<u64> ok_bits;// indexed by (v2 * m1 + v1)
    int ok_cnt;
    double surv_ratio;

    inline bool is_ok(i64 v1, i64 v2) const {
        u64 idx = (u64)v2 * (u64)m1 + (u64)v1;
        return (ok_bits[idx >> 6] >> (idx & 63)) & 1ULL;
    }
    inline u64 allowed_mask(const array<i64, 6>& c) const {
        i64 v1 = 0;
        for (int i = 0; i < 6; ++i) v1 += (w1[i] * (c[i] % m1));
        v1 %= m1;
        i64 v2 = 0;
        if (m2 > 1) {
            for (int i = 0; i < 6; ++i) v2 += (w2[i] * (c[i] % m2));
            v2 %= m2;
        }
        u64 base = (u64)v2 * (u64)m1;
        u64 mask = 0;
        i64 cur = v1;
        for (int t = 0; t < ell; ++t) {
            u64 idx = base + (u64)cur;
            if ((ok_bits[idx >> 6] >> (idx & 63)) & 1ULL) mask |= (1ULL << t);
            cur += step1;
            if (cur >= m1) cur -= m1;
        }
        return mask;
    }
};

// Level 2D filter (when BOTH m1 and m2 refine at step ell, or p=11, p=3 log, p=5 log)
struct Level2DFilter {
    string name;
    i64 m1, m2;
    array<i64, 6> w1, w2;
    vector<u64> ok_bits; // indexed by (v1 * m2 + v2)
    inline bool check(const array<i64, 6>& c) const {
        i64 s1 = 0, s2 = 0;
        for (int i = 0; i < 6; ++i) {
            s1 += w1[i] * (c[i] % m1);
            s2 += w2[i] * (c[i] % m2);
        }
        u64 idx = (u64)(s1 % m1) * (u64)m2 + (u64)(s2 % m2);
        return (ok_bits[idx >> 6] >> (idx & 63)) & 1ULL;
    }
};

bool invert_6x6_mod(const int A[6][6], int ell, int Minv[6][6]) {
    int aug[6][12];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            aug[i][j] = (A[i][j] % ell + ell) % ell;
            aug[i][6 + j] = (i == j) ? 1 : 0;
        }
    for (int col = 0; col < 6; ++col) {
        int piv = -1;
        for (int r = col; r < 6; ++r) if (aug[r][col] != 0) { piv = r; break; }
        if (piv == -1) return false;
        if (piv != col) for (int j = 0; j < 12; ++j) swap(aug[col][j], aug[piv][j]);
        int inv_p = (int)invmod(aug[col][col], ell);
        for (int j = 0; j < 12; ++j) aug[col][j] = (aug[col][j] * inv_p) % ell;
        for (int r = 0; r < 6; ++r) {
            if (r == col || aug[r][col] == 0) continue;
            int fac = aug[r][col];
            for (int j = 0; j < 12; ++j) aug[r][j] = (aug[r][j] - fac * aug[col][j] % ell + ell) % ell;
        }
    }
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            Minv[i][j] = aug[i][6 + j];
    return true;
}

// =========================================================================
// Build FilterMaster for a good prime (supports cyclic AND 2-gen non-cyclic!)
// =========================================================================
bool build_good_prime_full(int p, i64 M, const map<int,int>& nc_exp, const map<int,int>& B_final_fac, FilterMaster& out) {
    struct SylowSpec {
        int ell, m1_e, m2_e;
        i64 proj_mult; // maps J(F_p) onto the ell-Sylow quotient Z/m1_e x Z/m2_e
    };
    vector<SylowSpec> specs;
    i64 m1_tot = 1, m2_tot = 1;
    i64 exp_quot = 1; // lcm of exponents of all Sylows in quotient (= m1_tot)

    for (auto &[ell, eB] : B_final_fac) {
        i64 tmp = M; int eM = 0;
        while (tmp % ell == 0) { tmp /= ell; eM++; }
        if (eM == 0) continue;
        i64 ell_pow_eM = 1; for (int k = 0; k < eM; ++k) ell_pow_eM *= ell;
        auto it = nc_exp.find(ell);
        if (it == nc_exp.end()) {
            // Cyclic ell-Sylow Z/ell^eM
            int e1 = min(eB, eM);
            i64 h1 = 1; for (int k = 0; k < e1; ++k) h1 *= ell;
            i64 pmult = (M / ell_pow_eM) * (ell_pow_eM / h1);
            specs.push_back({ell, (int)h1, 1, pmult});
            m1_tot *= h1;
        } else {
            int a = it->second;
            int b = eM - a;
            if (b > a) return false; // 3+ generators (rare, e.g. p=337) -> skip safely
            int e1 = min(eB, a);
            int shift = max(0, a - eB);
            int e2 = max(0, b - shift);
            i64 h1 = 1; for (int k = 0; k < e1; ++k) h1 *= ell;
            i64 h2 = 1; for (int k = 0; k < e2; ++k) h2 *= ell;
            i64 ell_shift = 1; for (int k = 0; k < shift; ++k) ell_shift *= ell;
            // Multiplying by (M / ell^eM) * ell^shift kills all other Sylows AND projects Z/ell^a x Z/ell^b onto Z/h1 x Z/h2!
            i64 pmult = (M / ell_pow_eM) * ell_shift;
            specs.push_back({ell, (int)h1, (int)h2, pmult});
            m1_tot *= h1;
            m2_tot *= h2;
        }
    }
    if (m1_tot <= 1) return false;
    exp_quot = m1_tot;

    JacFp J(p);
    auto bas = J.basis();

    // Common base multiplier: kill all Sylows NOT in B_final and excess exponent!
    // Actually: gcd of all proj_mults!
    i64 base_mult = specs[0].proj_mult;
    for (size_t i = 1; i < specs.size(); ++i) base_mult = gcd64(base_mult, specs[i].proj_mult);

    struct SylowTab {
        int ell, m1_e, m2_e;
        i64 rel_mult; // proj_mult / base_mult
        unordered_map<Div, pair<int,int>, DivHash> d2pair;
    };
    vector<SylowTab> tabs;
    tabs.reserve(specs.size());

    // Collect some smooth points once for generator search
    vector<Div> pool(bas.begin(), bas.end());
    for (i64 x = 0; x < p && pool.size() < 40; ++x) {
        i64 fx = J.evalF(x);
        if (fx > 0 && powmod(fx, (p - 1) / 2, p) == 1) {
            pool.push_back(J.pt_minus_infp(x, J.tonelli(fx)));
        }
    }

    for (const auto& sp : specs) {
        SylowTab st;
        st.ell = sp.ell; st.m1_e = sp.m1_e; st.m2_e = sp.m2_e;
        st.rel_mult = sp.proj_mult / base_mult;

        // Find g1 of exact order m1_e
        Div g1 = J.zero; bool found1 = false;
        for (const auto& D : pool) {
            Div Q = J.mul(sp.proj_mult, D);
            if (Q == J.zero) continue;
            if (J.mul(sp.m1_e / sp.ell, Q) != J.zero && J.mul(sp.m1_e, Q) == J.zero) {
                g1 = Q; found1 = true; break;
            }
        }
        if (!found1) return false;

        unordered_map<Div, int, DivHash> in_g1;
        Div cur = J.zero;
        for (int k = 0; k < sp.m1_e; ++k) {
            in_g1[cur] = k;
            cur = J.add(cur, g1);
        }
        if (cur != J.zero || (int)in_g1.size() != sp.m1_e) return false;

        if (sp.m2_e == 1) {
            st.d2pair.reserve(sp.m1_e * 2 + 4);
            for (auto& kv : in_g1) st.d2pair[kv.first] = {kv.second, 0};
        } else {
            // Find g2 of order m2_e disjoint from <g1>!
            // Try elements Q = sp.proj_mult * D; find one whose order mod <g1> is m2_e!
            Div g2 = J.zero; bool found2 = false;
            for (const auto& D : pool) {
                Div Q = J.mul(sp.proj_mult, D);
                if (in_g1.count(Q)) continue;
                // Check if (m2_e / ell) * Q is NOT in <g1>
                if (in_g1.count(J.mul(sp.m2_e / sp.ell, Q))) continue;
                Div m2Q = J.mul(sp.m2_e, Q);
                auto it = in_g1.find(m2Q);
                if (it == in_g1.end()) continue;
                int c1_val = it->second;
                if (c1_val % sp.m2_e != 0) continue;
                int shift_k = (sp.m1_e - (c1_val / sp.m2_e)) % sp.m1_e;
                Div cand = J.add(Q, J.mul(shift_k, g1));
                if (J.mul(sp.m2_e, cand) == J.zero && !in_g1.count(J.mul(sp.m2_e / sp.ell, cand))) {
                    g2 = cand; found2 = true; break;
                }
            }
            if (!found2) return false;
            st.d2pair.reserve((size_t)sp.m1_e * sp.m2_e * 2 + 4);
            Div cur2 = J.zero;
            for (int k2 = 0; k2 < sp.m2_e; ++k2) {
                Div cur1 = cur2;
                for (int k1 = 0; k1 < sp.m1_e; ++k1) {
                    st.d2pair[cur1] = {k1, k2};
                    cur1 = J.add(cur1, g1);
                }
                cur2 = J.add(cur2, g2);
            }
            if ((int)st.d2pair.size() != sp.m1_e * sp.m2_e) return false;
        }
        tabs.push_back(std::move(st));
    }

    // Precompute CRT coefficients for m1_tot and m2_tot
    vector<i64> crt1(tabs.size(), 0), crt2(tabs.size(), 0);
    for (size_t j = 0; j < tabs.size(); ++j) {
        i64 mj = tabs[j].m1_e, Mj = m1_tot / mj;
        crt1[j] = ((__int128)Mj * invmod_general(Mj, mj)) % m1_tot;
        if (tabs[j].m2_e > 1) {
            i64 nj = tabs[j].m2_e, Nj = m2_tot / nj;
            crt2[j] = ((__int128)Nj * invmod_general(Nj, nj)) % m2_tot;
        }
    }

    auto dlog = [&](const Div& D) -> pair<i64, i64> {
        Div Db = J.mul(base_mult, D);
        i64 a1 = 0, a2 = 0;
        for (size_t j = 0; j < tabs.size(); ++j) {
            Div Q = J.mul(tabs[j].rel_mult, Db);
            auto it = tabs[j].d2pair.find(Q);
            assert(it != tabs[j].d2pair.end());
            a1 = (a1 + (__int128)crt1[j] * it->second.first) % m1_tot;
            if (tabs[j].m2_e > 1) a2 = (a2 + (__int128)crt2[j] * it->second.second) % m2_tot;
        }
        return {a1, a2};
    };

    out.p = p; out.m1 = m1_tot; out.m2 = m2_tot;
    for (int i = 0; i < 6; ++i) {
        auto pr = dlog(bas[i]);
        out.w1[i] = pr.first; out.w2[i] = pr.second;
    }

    // Self-verify (0, 36) = -2*B1 - 2*B2 - 2*B3!
    {
        auto d0 = dlog(J.pt_minus_infp(0, 36 % p));
        i64 e1 = modp(-2 * out.w1[0] - 2 * out.w1[1] - 2 * out.w1[2], m1_tot);
        i64 e2 = modp(-2 * out.w2[0] - 2 * out.w2[1] - 2 * out.w2[2], m2_tot);
        assert(d0.first == e1 && d0.second == e2);
    }

    // Collect Erdős-locus image
    set<pair<i64, i64>> es;
    es.insert({0, 0});
    i64 sh1 = modp(-out.w1[0], m1_tot), sh2 = modp(-out.w2[0], m2_tot);
    es.insert({sh1, sh2});
    i64 half = (p - 1) / 2;
    for (i64 x = 0; x < p; ++x) {
        i64 fx = J.evalF(x);
        if (fx == 0) {
            if (J.erdos_pt_passes(x, 0)) es.insert(dlog(J.pt_minus_infp(x, 0)));
        } else if (powmod(fx, half, p) == 1) {
            i64 y = J.tonelli(fx);
            bool okp = J.erdos_pt_passes(x, y);
            bool okm = J.erdos_pt_passes(x, p - y);
            if (okp || okm) {
                auto dl = dlog(J.pt_minus_infp(x, y));
                if (okp) es.insert(dl);
                if (okm) es.insert({modp(sh1 - dl.first, m1_tot), modp(sh2 - dl.second, m2_tot)});
            }
        }
    }
    out.E_vals.assign(es.begin(), es.end());
    return true;
}


// Direct affine cross-check: enumerate ALL (u, v) in F_p^2 with v != 0 and F(u) == 12*F(v) (mod p)
// plus the blow-up of (0,0) at (t, y) = (12, -5*(12^3 - 12)), and assert EXACT set equality with erdos_pt_passes!
pair<int,int> verify_affine_exact(i64 p) {
    JacFp J(p);
    auto F5 = [&](i64 x) -> i64 {
        i64 x2 = (x * x) % p;
        return (((x * modp(x2 - 1, p)) % p) * modp(x2 - 4, p)) % p;
    };
    auto F5p = [&](i64 x) -> i64 {
        i64 x2 = (x * x) % p, x4 = (x2 * x2) % p;
        return modp(5 * x4 - 15 * x2 + 4, p);
    };
    unordered_map<i64, vector<i64>> by_F;
    by_F.reserve(p);
    for (i64 u = 0; u < p; ++u) by_F[F5(u)].push_back(u);

    set<pair<i64,i64>> affine_pts;
    int smooth_affine_uv = 0;
    bool found_733_witness = false;
    for (i64 v = 1; v < p; ++v) {
        i64 target = (12LL * F5(v)) % p;
        auto it = by_F.find(target);
        if (it == by_F.end()) continue;
        i64 inv_v = invmod(v, p);
        i64 v2 = (v * v) % p;
        for (i64 u : it->second) {
            if (F5p(u) != 0 || F5p(v) != 0) smooth_affine_uv++;
            i64 t = (u * inv_v) % p;
            i64 t2 = (t * t) % p, t3 = (t2 * t) % p, t5 = (t3 * t2) % p;
            i64 y = modp(2 * modp(t5 - 12, p) * v2 - 5 * modp(t3 - 12, p), p);
            assert(modp(y * y - J.evalF(t), p) == 0);
            affine_pts.insert({t, y});
            if (p == 733 && u == 300 && v == 26) {
                assert(F5p(u) != 0 && F5p(v) != 0);
                assert(t == 519 && y == 730);
                found_733_witness = true;
            }
        }
    }
    if (p == 733) assert(found_733_witness);
    // Blow-up of (0,0): t = 12 mod p, y = -5*(12^3 - 12) mod p
    i64 t0 = 12 % p;
    i64 y0 = modp(-5 * modp(powmod(t0, 3, p) - 12, p), p);
    assert(modp(y0 * y0 - J.evalF(t0), p) == 0);
    affine_pts.insert({t0, y0});

    set<pair<i64,i64>> formula_pts;
    i64 half = (p - 1) / 2;
    for (i64 t = 0; t < p; ++t) {
        i64 fx = J.evalF(t);
        if (fx == 0) {
            if (J.erdos_pt_passes(t, 0)) formula_pts.insert({t, 0});
        } else if (powmod(fx, half, p) == 1) {
            i64 y = J.tonelli(fx);
            if (J.erdos_pt_passes(t, y)) formula_pts.insert({t, y});
            if (J.erdos_pt_passes(t, p - y)) formula_pts.insert({t, p - y});
        }
    }
    if (affine_pts != formula_pts) {
        cerr << "FATAL AFFINE MISMATCH AT p=" << p << "!\n";
        exit(1);
    }
    return {(int)formula_pts.size(), smooth_affine_uv};
}

int main() {
    vector<int> chain = {2, 2, 2, 3, 3, 7, 3, 5, 13, 11, 41};
    map<int, int> B_final_fac;
    for (int ell : chain) B_final_fac[ell]++;

    // Read old cache to get exact prime list and compare!
    vector<FilterMaster> old_cache;
    {
        ifstream cin_old("../../wave_v151/w3_h12_mws_crush/good_primes_full_cache_v151.txt");
        assert(cin_old.good());
        int ng; cin_old >> ng;
        for (int i = 0; i < ng; ++i) {
            FilterMaster m; int ne;
            cin_old >> m.p >> m.m1 >> m.m2;
            for (int j = 0; j < 6; ++j) cin_old >> m.w1[j];
            for (int j = 0; j < 6; ++j) cin_old >> m.w2[j];
            cin_old >> ne; m.E_vals.resize(ne);
            for (int j = 0; j < ne; ++j) cin_old >> m.E_vals[j].first >> m.E_vals[j].second;
            old_cache.push_back(std::move(m));
        }
    }

    // Read M and nc_exp from h12_erdos_primes_20000.tsv
    struct RawPrime { int p, N1, E_cnt; i64 M; map<int,int> nc_exp; };
    map<int, RawPrime> tsv_map;
    {
        ifstream fin("../../wave_v150/k5_h12_mws/h12_erdos_primes_20000.tsv");
        assert(fin.good());
        string line; getline(fin, line);
        while (getline(fin, line)) {
            if (line.empty()) continue;
            stringstream ss(line);
            RawPrime rp; string nc;
            ss >> rp.p >> rp.N1 >> rp.E_cnt >> rp.M >> nc;
            if (nc != "-") {
                stringstream nss(nc); string part;
                while (getline(nss, part, ',')) {
                    size_t col = part.find(':'), car = part.find('^');
                    rp.nc_exp[stoi(part.substr(0, car))] = stoi(part.substr(col + 1));
                }
            }
            tsv_map[rp.p] = std::move(rp);
        }
    }

    vector<FilterMaster> new_cache(old_cache.size());
    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < old_cache.size(); ++i) {
        int p = old_cache[i].p;
        auto& rp = tsv_map.at(p);
        verify_affine_exact(p);
        bool ok = build_good_prime_full(rp.p, rp.M, rp.nc_exp, B_final_fac, new_cache[i]);
        assert(ok);
        // Apply exact same B1_sym check as mws_h12_turbo_v151.cpp
        auto& m = new_cache[i];
        assert((4 * m.w1[0]) % gcd64(m.m1, 8) == 0 && (4 * m.w2[0]) % gcd64(m.m2, 8) == 0);
    }

    // Write fixed cache
    ofstream cout_new("good_primes_full_cache_v151_FIXED.txt");
    cout_new << new_cache.size() << "\n";
    for (const auto& m : new_cache) {
        cout_new << m.p << " " << m.m1 << " " << m.m2 << "\n";
        for (int j = 0; j < 6; ++j) cout_new << m.w1[j] << (j<5?" ":"\n");
        for (int j = 0; j < 6; ++j) cout_new << m.w2[j] << (j<5?" ":"\n");
        cout_new << m.E_vals.size() << "\n";
        for (const auto& pr : m.E_vals) cout_new << pr.first << " " << pr.second << "\n";
    }
    cout_new.close();

    // Diff old vs new in quotient coordinates (note: generator choice is deterministic so w1,w2 should match!)
    int n_diff_primes = 0, total_added = 0, total_removed = 0;
    cout << "ALL " << new_cache.size() << " good primes rebuilt AND 100% cross-checked against affine F(u) == 12*F(v) (mod p)!\n";
    cout << "Verified (u,v)=(300,26) mod 733 -> (t,y)=(519,730) is INCLUDED!\n\n";
    cout << "Primes where quotient E_vals CHANGED (old -> fixed):\n";
    for (size_t i = 0; i < old_cache.size(); ++i) {
        const auto& o = old_cache[i];
        const auto& n = new_cache[i];
        assert(o.p == n.p && o.m1 == n.m1 && o.m2 == n.m2 && o.w1 == n.w1 && o.w2 == n.w2);
        set<pair<i64,i64>> so(o.E_vals.begin(), o.E_vals.end());
        set<pair<i64,i64>> sn(n.E_vals.begin(), n.E_vals.end());
        if (so != sn) {
            n_diff_primes++;
            int add_c = 0, rem_c = 0;
            for (auto& x : sn) if (!so.count(x)) add_c++;
            for (auto& x : so) if (!sn.count(x)) rem_c++;
            total_added += add_c; total_removed += rem_c;
            cout << "  p=" << setw(5) << n.p << " (m=" << n.m1 << "x" << n.m2 << "): |E| "
                 << o.E_vals.size() << " -> " << n.E_vals.size()
                 << " (+" << add_c << " restored, -" << rem_c << " false removed)\n";
        }
    }
    cout << "Summary: " << n_diff_primes << " primes changed in quotient (+" << total_added << " restored, -" << total_removed << " false removed).\n";
    return 0;
}
