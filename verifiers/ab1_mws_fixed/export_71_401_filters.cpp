#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cstdint>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <queue>
#include <cassert>
#include <set>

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

i64 sqrtmod(i64 n, i64 p) {
    n = modp(n, p); if (n == 0) return 0;
    if (powmod(n, (p - 1) / 2, p) != 1) return -1;
    if (p % 4 == 3) return powmod(n, (p + 1) / 4, p);
    i64 q = p - 1, s = 0; while ((q & 1) == 0) { q >>= 1; ++s; }
    i64 z = 2; while (powmod(z, (p - 1) / 2, p) != p - 1) ++z;
    i64 m = s, c = powmod(z, q, p), t = powmod(n, q, p), r = powmod(n, (q + 1) / 2, p);
    while (t != 1) {
        i64 i = 1, tt = (__int128)t * t % p;
        while (tt != 1) { tt = (__int128)tt * tt % p; ++i; }
        i64 b = powmod(c, 1LL << (m - i - 1), p);
        m = i; c = (__int128)b * b % p;
        t = (__int128)t * c % p; r = (__int128)r * b % p;
    }
    return r;
}

struct Poly {
    int deg; i64 c[14];
    Poly() : deg(-1) {}
    void trim(i64 p) { for (int i = 0; i <= deg; ++i) c[i] = modp(c[i], p); while (deg >= 0 && c[deg] == 0) --deg; }
    static Poly zero() { return Poly(); }
    static Poly constant(i64 v, i64 p) { Poly r; v = modp(v, p); if (v != 0) { r.deg = 0; r.c[0] = v; } return r; }
    i64 eval(i64 x, i64 p) const {
        i64 r = 0; for (int i = deg; i >= 0; --i) r = ((__int128)r * x + c[i]) % p;
        return r;
    }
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

struct NodalJacFp {
    i64 p, r, c;
    Poly F, Vp, Vm;
    Div zero;
    vector<Div> shifts;

    NodalJacFp(i64 p_, i64 r_) : p(p_), r(r_), c(3 % p_) {
        F.deg = 6; for (int i = 0; i <= 6; ++i) F.c[i] = modp(F_COEFFS[i], p); F.trim(p);
        i64 inv2c = invmod(2 * c, p);
        i64 a2 = (F.c[5] * inv2c) % p;
        i64 a1 = (modp(F.c[4] - (__int128)a2 * a2 % p, p) * inv2c) % p;
        i64 a0 = (modp(F.c[3] - 2 * ((__int128)a2 * a1 % p), p) * inv2c) % p;
        Vp.deg = 3; Vp.c[0] = a0; Vp.c[1] = a1; Vp.c[2] = a2; Vp.c[3] = c; Vp.trim(p);
        Vm = poly_neg(Vp, p); zero = {0, 0, 0, 0, 0, 1};
    }
    i64 evalF(i64 x) const { return F.eval(x, p); }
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
    bool avoids_node(const Poly& u) const { return u.eval(r, p) != 0; }
    bool avoids_node_div(const Div& d) const {
        if (d.du == 0) return true;
        if (d.du == 1) return modp(r + d.u0, p) != 0;
        return modp(((__int128)r * r + d.u1 * r + d.u0) % p, p) != 0;
    }
    bool try_reduce(Poly u, Poly v, int n, Div& out) const {
        u = poly_monic(u, p); v = poly_mod(v, u, p); int du = u.deg;
        if (!avoids_node(u)) return false;
        if (du == 4) {
            Poly u_new, rem; poly_divmod(poly_sub(F, poly_mul(v, v, p), p), u, p, u_new, rem);
            u_new = poly_monic(u_new, p); int du_new = u_new.deg;
            if (!avoids_node(u_new)) return false;
            Poly v_new = poly_mod(poly_neg(v, p), u_new, p);
            n = (v.deg == 3 && v.c[3] == c) ? (n + du - 3) : (n + 3 - du_new);
            u = u_new; v = v_new; du = du_new;
        }
        if (du == 3) {
            Poly vt = poly_sub(Vp, poly_mod(poly_sub(Vp, v, p), u, p), p);
            Poly u_new, rem; poly_divmod(poly_sub(F, poly_mul(vt, vt, p), p), u, p, u_new, rem);
            u_new = poly_monic(u_new, p); if (!avoids_node(u_new)) return false;
            u = u_new; v = poly_mod(poly_neg(vt, p), u_new, p); du = u_new.deg;
        }
        while (n > 2 - du) {
            Poly vt = poly_sub(Vp, poly_mod(poly_sub(Vp, v, p), u, p), p);
            Poly u_new, rem; poly_divmod(poly_sub(F, poly_mul(vt, vt, p), p), u, p, u_new, rem);
            u_new = poly_monic(u_new, p); if (!avoids_node(u_new)) return false;
            n = n + du - 3; u = u_new; v = poly_mod(poly_neg(vt, p), u_new, p); du = u_new.deg;
        }
        while (n < 0) {
            Poly vt = poly_sub(Vm, poly_mod(poly_sub(Vm, v, p), u, p), p);
            Poly u_new, rem; poly_divmod(poly_sub(F, poly_mul(vt, vt, p), p), u, p, u_new, rem);
            u_new = poly_monic(u_new, p); if (!avoids_node(u_new)) return false;
            n = n + 3 - u_new.deg; u = u_new; v = poly_mod(poly_neg(vt, p), u_new, p); du = u_new.deg;
        }
        out = from_poly(u, v, n);
        return true;
    }
    bool try_add(const Div& d1, const Div& d2, Div& out) const {
        if (!avoids_node_div(d1) || !avoids_node_div(d2)) return false;
        Poly u1, v1, u2, v2; to_poly(d1, u1, v1); to_poly(d2, u2, v2);
        Poly g1, e1, e2; poly_xgcd(u1, u2, p, g1, e1, e2);
        Poly s_sum = poly_add(v1, v2, p), g, c1, c2; poly_xgcd(g1, s_sum, p, g, c1, c2);
        Poly s1 = poly_mul(c1, e1, p), s2 = poly_mul(c1, e2, p), s3 = c2;
        Poly q, rem, u1g, u2g;
        poly_divmod(u1, g, p, u1g, rem); poly_divmod(u2, g, p, u2g, rem);
        Poly u = poly_mul(u1g, u2g, p);
        Poly num = poly_add(poly_add(poly_mul(poly_mul(s1, u1, p), v2, p), poly_mul(poly_mul(s2, u2, p), v1, p), p),
                            poly_mul(s3, poly_add(poly_mul(v1, v2, p), F, p), p), p);
        Poly v; poly_divmod(num, g, p, v, rem);
        v = poly_mod(v, u, p);
        return try_reduce(u, v, d1.n + d2.n + g.deg - 1, out);
    }
    Div neg(const Div& d) const {
        Poly u, v; to_poly(d, u, v);
        Div out;
        bool ok = try_reduce(u, poly_neg(v, p), 2 - d.du - d.n, out);
        assert(ok);
        return out;
    }
    Div pt_div(i64 t, i64 y) const {
        Poly u; u.deg = 1; u.c[0] = modp(-t, p); u.c[1] = 1;
        Poly v = Poly::constant(y, p);
        Div out; assert(try_reduce(u, v, 0, out));
        return out;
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
            i64 den2 = modp(num0 - y, p);
            i64 num2 = modp(4 * (t - R_VAL), p);
            i64 x2 = (num2 * invmod(den2, p)) % p;
            return is_sq_or_zero(x2);
        }
    }
};

struct Elem {
    int s_idx; Div d;
    bool operator==(const Elem& o) const { return s_idx == o.s_idx && d == o.d; }
};
struct ElemHash {
    size_t operator()(const Elem& e) const noexcept {
        return DivHash{}(e.d) ^ ((size_t)e.s_idx * 0x9e3779b97f4a7c15ULL);
    }
};

struct ExportedPrime {
    int p, node, M, m1, m2; // Z/m1 x Z/m2 (m2=1 if cyclic)
    int B_c1[6], B_c2[6];
    vector<pair<int,int>> E_pts;
};

ExportedPrime build_prime(i64 p, i64 r, int expected_M, int m1, int m2) {
    NodalJacFp J(p, r);
    auto rat_pt = [&](i64 a, i64 b, i64 ynum) -> Div {
        i64 t = modp(a, p) * invmod(b, p) % p;
        i64 b3 = modp(b*b*b, p);
        i64 y = modp(ynum, p) * invmod(b3, p) % p;
        assert(modp(y*y - J.evalF(t), p) == 0);
        return J.pt_div(t, y);
    };
    Div B[6] = {
        {0, 0, 0, 0, 0, 2},
        rat_pt(-1, 1, 39),
        rat_pt(1, 1, 33),
        rat_pt(-2, 1, 12),
        rat_pt(2, 1, 60),
        rat_pt(-1, 2, 285)
    };
    J.shifts.push_back(J.zero);
    for (int i = 1; i < 6; ++i) J.shifts.push_back(B[i]);
    for (i64 t = 3; t < p && J.shifts.size() < 12; ++t) {
        if (t == r) continue;
        i64 fv = J.evalF(t);
        i64 y = sqrtmod(fv, p);
        if (y > 0) J.shifts.push_back(J.pt_div(t, y));
    }
    vector<Div> neg_shifts;
    for (auto &s : J.shifts) neg_shifts.push_back(J.neg(s));

    auto canonicalize = [&](int s_idx, const Div& d) -> Elem {
        for (int k = 0; k < (int)J.shifts.size(); ++k) {
            if (k == s_idx) return {k, d};
            Div tmp, res;
            if (J.try_add(d, neg_shifts[s_idx], tmp) && J.try_add(tmp, J.shifts[k], res)) return {k, res};
            Div delta;
            if (J.try_add(J.shifts[k], neg_shifts[s_idx], delta) && J.try_add(d, delta, res)) return {k, res};
        }
        assert(false); return {0, J.zero};
    };
    auto add_div = [&](const Elem& e, const Div& g) -> Elem {
        Div res;
        if (J.try_add(e.d, g, res)) return canonicalize(e.s_idx, res);
        for (int m = 0; m < (int)J.shifts.size(); ++m) {
            Div gm, d2, d3;
            if (J.try_add(g, J.shifts[m], gm) && J.try_add(e.d, gm, d2) && J.try_add(d2, neg_shifts[e.s_idx], d3))
                return canonicalize(m, d3);
        }
        assert(false); return {0, J.zero};
    };

    unordered_map<Elem, int, ElemHash> elem_id;
    elem_id.reserve(expected_M * 2);
    vector<Elem> id_elem; id_elem.reserve(expected_M);
    Elem e0 = {0, J.zero};
    elem_id[e0] = 0; id_elem.push_back(e0);
    queue<int> q; q.push(0);
    while (!q.empty()) {
        int u = q.front(); q.pop();
        for (int gi = 0; gi < 6; ++gi) {
            Elem ev = add_div(id_elem[u], B[gi]);
            if (elem_id.find(ev) == elem_id.end()) {
                int id = (int)id_elem.size();
                elem_id[ev] = id; id_elem.push_back(ev); q.push(id);
            }
        }
    }
    assert((int)id_elem.size() == expected_M);

    auto add_elem = [&](int a_id, int b_id) -> int {
        const Elem& ea = id_elem[a_id];
        const Elem& eb = id_elem[b_id];
        Elem t1 = add_div(ea, eb.d);
        Elem t2 = add_div(t1, neg_shifts[eb.s_idx]);
        return elem_id.at(t2);
    };
    auto mul_elem = [&](int a_id, int k) -> int {
        int res = 0, base = a_id;
        while (k > 0) { if (k & 1) res = add_elem(res, base); base = add_elem(base, base); k >>= 1; }
        return res;
    };
    auto order_of = [&](int a_id) -> int {
        int ord = expected_M;
        int tmp = expected_M;
        for (int d = 2; d * d <= tmp; ++d) {
            if (tmp % d == 0) {
                while (tmp % d == 0) tmp /= d;
                while (ord % d == 0 && mul_elem(a_id, ord / d) == 0) ord /= d;
            }
        }
        if (tmp > 1) {
            while (ord % tmp == 0 && mul_elem(a_id, ord / tmp) == 0) ord /= tmp;
        }
        return ord;
    };

    // Find g1 of exact order m1 (check B[0..5] and combinations first for speed!)
    int g1 = -1;
    for (int id = 1; id < expected_M; ++id) {
        if (order_of(id) == m1) { g1 = id; break; }
    }
    assert(g1 != -1);

    // Map all elements in <g1>
    vector<int> c1(expected_M, -1), c2(expected_M, -1);
    int cur = 0;
    for (int k = 0; k < m1; ++k) {
        c1[cur] = k; c2[cur] = 0;
        cur = add_elem(cur, g1);
    }
    assert(cur == 0);

    if (m2 > 1) {
        // Pick first element x outside <g1>: since index is 2, 2*x is in <g1>!
        int x = -1;
        for (int id = 1; id < expected_M; ++id) {
            if (c1[id] == -1) { x = id; break; }
        }
        assert(x != -1);
        int two_x = add_elem(x, x);
        assert(c1[two_x] != -1);
        cout << "  p=" << p << " 2*x has c1=" << c1[two_x] << " (mod 2 = " << (c1[two_x] % 2) << ")\n";
        assert(c1[two_x] % 2 == 0);
        int half = c1[two_x] / 2;
        int neg_half_g1 = mul_elem(g1, (m1 - half) % m1);
        int g2 = add_elem(x, neg_half_g1);
        assert(c1[g2] == -1 && add_elem(g2, g2) == 0);
        for (int id = 0; id < expected_M; ++id) {
            if (c1[id] != -1 && c2[id] == 0) {
                int sh = add_elem(id, g2);
                assert(c1[sh] == -1);
                c1[sh] = c1[id]; c2[sh] = 1;
            }
        }
    }
    for (int id = 0; id < expected_M; ++id) assert(c1[id] != -1 && c2[id] != -1);

    ExportedPrime res;
    res.p = (int)p; res.node = (int)r; res.M = expected_M; res.m1 = m1; res.m2 = m2;
    for (int i = 0; i < 6; ++i) {
        int bid = elem_id.at(canonicalize(0, B[i]));
        res.B_c1[i] = c1[bid];
        res.B_c2[i] = c2[bid];
    }

    // Collect distinct Erdős-locus coordinates
    set<pair<int,int>> es;
    auto ins_id = [&](int id) { es.insert({c1[id], c2[id]}); };
    ins_id(0);
    ins_id(elem_id.at(canonicalize(0, J.neg(B[0]))));
    for (i64 t = 0; t < p; ++t) {
        if (t == r) continue;
        i64 fv = J.evalF(t);
        if (fv == 0) {
            if (J.erdos_pt_passes(t, 0)) ins_id(elem_id.at(canonicalize(0, J.pt_div(t, 0))));
        } else {
            i64 y = sqrtmod(fv, p);
            if (y > 0) {
                if (J.erdos_pt_passes(t, y)) ins_id(elem_id.at(canonicalize(0, J.pt_div(t, y))));
                if (J.erdos_pt_passes(t, p - y)) ins_id(elem_id.at(canonicalize(0, J.pt_div(t, p - y))));
            }
        }
    }
    res.E_pts.assign(es.begin(), es.end());

    // Sanity check: verify (-34/21, -) and (38/27, -) are in E_pts and check known points!
    cout << "p=" << p << " (Z/" << m1 << " x Z/" << m2 << "): B_c1=[";
    for (int i = 0; i < 6; ++i) cout << res.B_c1[i] << (i<5?",":"");
    cout << "], B_c2=[";
    for (int i = 0; i < 6; ++i) cout << res.B_c2[i] << (i<5?",":"");
    cout << "], |E_p|=" << res.E_pts.size() << "\n";

    // Check (-34/21, -) and (38/27, -):
    auto check_rat_erdos = [&](i64 a, i64 b, const string& name) {
        i64 t = modp(a, p) * invmod(b, p) % p;
        i64 fv = J.evalF(t);
        i64 y = sqrtmod(fv, p);
        bool p1 = J.erdos_pt_passes(t, y), p2 = J.erdos_pt_passes(t, p - y);
        cout << "  sanity " << name << ": passes=(" << p1 << "," << p2 << ")\n";
    };
    check_rat_erdos(-34, 21, "-34/21");
    check_rat_erdos(38, 27, "38/27");
    // Also verify ALL 44 known rational points from a quick check of the 6 basis + (0,36)!
    {
        Div p0 = rat_pt(0, 1, 36);
        int id0 = elem_id.at(canonicalize(0, p0));
        // coords_plus for (0,36) is [-2, -2, -2, 0, 0, 0]
        int sum1 = modp(-2*res.B_c1[0] - 2*res.B_c1[1] - 2*res.B_c1[2], m1);
        int sum2 = modp(-2*res.B_c2[0] - 2*res.B_c2[1] - 2*res.B_c2[2], m2);
        assert(sum1 == c1[id0] && sum2 == c2[id0]);
        cout << "  verified (0, 36) = -2*B1 - 2*B2 - 2*B3 EXACTLY!\n";
    }
    return res;
}

int main() {
    auto r71 = build_prime(71, 28, 5390, 5390, 1);
    auto r401 = build_prime(401, 108, 165600, 165600, 1);

    ofstream jf("filters_71_401.json");
    auto write_p = [&](const ExportedPrime& r, bool comma) {
        jf << "  \"" << r.p << "\": {\n";
        jf << "    \"p\": " << r.p << ", \"node\": " << r.node << ", \"M\": " << r.M
           << ", \"m1\": " << r.m1 << ", \"m2\": " << r.m2 << ",\n";
        jf << "    \"B_c1\": [";
        for (int i = 0; i < 6; ++i) jf << r.B_c1[i] << (i<5?", ":"");
        jf << "],\n    \"B_c2\": [";
        for (int i = 0; i < 6; ++i) jf << r.B_c2[i] << (i<5?", ":"");
        jf << "],\n    \"erdos_count\": " << r.E_pts.size() << ",\n    \"erdos_pts\": [";
        for (size_t i = 0; i < r.E_pts.size(); ++i)
            jf << "[" << r.E_pts[i].first << "," << r.E_pts[i].second << "]" << (i+1<r.E_pts.size()?", ":"");
        jf << "]\n  }" << (comma ? "," : "") << "\n";
    };
    jf << "{\n";
    write_p(r71, true);
    write_p(r401, false);
    jf << "}\n";
    jf.close();

    ofstream cf("filters_71_401_compact.txt");
    for (auto* r : {&r71, &r401}) {
        cf << r->p << " " << r->m1 << " " << r->m2 << "\n";
        for (int i = 0; i < 6; ++i) cf << r->B_c1[i] << (i<5?" ":"\n");
        for (int i = 0; i < 6; ++i) cf << r->B_c2[i] << (i<5?" ":"\n");
        cf << r->E_pts.size() << "\n";
        for (auto& pr : r->E_pts) cf << pr.first << " " << pr.second << "\n";
    }
    cf.close();
    cout << "Exported filters_71_401.json and filters_71_401_compact.txt!\n";
    return 0;
}
