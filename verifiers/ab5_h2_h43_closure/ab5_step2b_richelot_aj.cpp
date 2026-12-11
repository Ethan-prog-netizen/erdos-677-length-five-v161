#include "mpfr_abi.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <string>
#include <vector>

// MISSION AB5 — Step 2B:
// High-Precision (28,000-Digit) Bost-Mestre Richelot AGM + Dual-Richelot
// Analytic-Jacobian Newton Abel-Jacobi Engine for H_2 and H_{4/3}
// (Erdos Problem #677, k = 5).
// Standalone C++17 engine with ZERO hardcoded workspace paths.

static double wall_sec() {
  using clk = std::chrono::steady_clock;
  static const auto t0 = clk::now();
  return std::chrono::duration<double>(clk::now() - t0).count();
}

static long get_peak_rss_kb() {
  std::ifstream f("/proc/self/status");
  std::string line;
  while (std::getline(f, line)) {
    if (line.rfind("VmHWM:", 0) == 0) {
      long kb = 0;
      sscanf(line.c_str() + 6, "%ld", &kb);
      return kb;
    }
  }
  return -1;
}

struct Cpx {
  mpc_t v;
  explicit Cpx(mpfr_prec_t p = 256) { mpc_init2(v, p); mpc_set_si(v, 0, MPC_RNDNN); }
  Cpx(const Cpx &o) { mpc_init2(v, o.v->re->_mpfr_prec); mpc_set(v, o.v, MPC_RNDNN); }
  Cpx &operator=(const Cpx &o) {
    if (this != &o) {
      mpfr_set_prec(v->re, o.v->re->_mpfr_prec);
      mpfr_set_prec(v->im, o.v->im->_mpfr_prec);
      mpc_set(v, o.v, MPC_RNDNN);
    }
    return *this;
  }
  Cpx(Cpx &&o) noexcept {
    v[0] = o.v[0];
    o.v->re->_mpfr_d = nullptr;
    o.v->im->_mpfr_d = nullptr;
  }
  Cpx &operator=(Cpx &&o) noexcept {
    if (this != &o) {
      if (v->re->_mpfr_d) mpc_clear(v);
      v[0] = o.v[0];
      o.v->re->_mpfr_d = nullptr;
      o.v->im->_mpfr_d = nullptr;
    }
    return *this;
  }
  ~Cpx() { if (v->re->_mpfr_d) mpc_clear(v); }
  std::complex<double> to_d() const {
    return {mpfr_get_d(v->re, MPFR_RNDN), mpfr_get_d(v->im, MPFR_RNDN)};
  }
};

static inline Cpx c_set_p(const Cpx &a, mpfr_prec_t p) { Cpx r(p); mpc_set(r.v, a.v, MPC_RNDNN); return r; }
static inline Cpx c_from_d(double re, double im, mpfr_prec_t p) { Cpx r(p); mpc_set_d_d(r.v, re, im, MPC_RNDNN); return r; }
static inline Cpx c_from_si(long x, mpfr_prec_t p) { Cpx r(p); mpc_set_si(r.v, x, MPC_RNDNN); return r; }
static inline Cpx c_add(const Cpx &a, const Cpx &b, mpfr_prec_t p) { Cpx r(p); mpc_add(r.v, a.v, b.v, MPC_RNDNN); return r; }
static inline Cpx c_sub(const Cpx &a, const Cpx &b, mpfr_prec_t p) { Cpx r(p); mpc_sub(r.v, a.v, b.v, MPC_RNDNN); return r; }
static inline Cpx c_mul(const Cpx &a, const Cpx &b, mpfr_prec_t p) { Cpx r(p); mpc_mul(r.v, a.v, b.v, MPC_RNDNN); return r; }
static inline Cpx c_div(const Cpx &a, const Cpx &b, mpfr_prec_t p) { Cpx r(p); mpc_div(r.v, a.v, b.v, MPC_RNDNN); return r; }
static inline Cpx c_neg(const Cpx &a, mpfr_prec_t p) { Cpx r(p); mpc_neg(r.v, a.v, MPC_RNDNN); return r; }
static inline Cpx c_sqrt(const Cpx &a, mpfr_prec_t p) { Cpx r(p); mpc_sqrt(r.v, a.v, MPC_RNDNN); return r; }
static inline Cpx c_exp(const Cpx &a, mpfr_prec_t p) { Cpx r(p); mpc_exp(r.v, a.v, MPC_RNDNN); return r; }
static inline Cpx c_mul2(const Cpx &a, long s, mpfr_prec_t p) {
  Cpx r(p);
  mpc_set(r.v, a.v, MPC_RNDNN);
  mpfr_mul_2si(r.v->re, r.v->re, s, MPFR_RNDN);
  mpfr_mul_2si(r.v->im, r.v->im, s, MPFR_RNDN);
  return r;
}
static inline double c_log10_abs(const Cpx &a) {
  mpfr_t ab, lg; mpfr_init2(ab, 128); mpfr_init2(lg, 128);
  mpc_abs(ab, a.v, MPFR_RNDN);
  double res = -999999.0;
  if (!mpfr_zero_p(ab)) { mpfr_log10(lg, ab, MPFR_RNDN); res = mpfr_get_d(lg, MPFR_RNDN); }
  mpfr_clear(ab); mpfr_clear(lg);
  return res;
}
static inline double fr_log10_abs(const mpfr_t a) {
  mpfr_t ab, lg; mpfr_init2(ab, 128); mpfr_init2(lg, 128);
  mpfr_abs(ab, a, MPFR_RNDN);
  double res = -999999.0;
  if (!mpfr_zero_p(ab)) { mpfr_log10(lg, ab, MPFR_RNDN); res = mpfr_get_d(lg, MPFR_RNDN); }
  mpfr_clear(ab); mpfr_clear(lg);
  return res;
}
static std::string fr_to_str(const mpfr_t x, int dps) {
  char *buf = nullptr;
  mpfr_asprintf(&buf, "%.*Rf", dps, x);
  std::string s(buf);
  mpfr_free_str(buf);
  return s;
}

struct Quad {
  Cpx c2, c1, c0;
  explicit Quad(mpfr_prec_t p = 256) : c2(p), c1(p), c0(p) {}
};

static Quad quad_from_roots(const Cpx &r1, const Cpx &r2, mpfr_prec_t p) {
  Quad q(p);
  mpc_set_si(q.c2.v, 1, MPC_RNDNN);
  q.c1 = c_neg(c_add(r1, r2, p), p);
  q.c0 = c_mul(r1, r2, p);
  return q;
}
static Cpx quad_eval(const Quad &q, const Cpx &x, mpfr_prec_t p) {
  return c_add(c_mul(c_add(c_mul(q.c2, x, p), q.c1, p), x, p), q.c0, p);
}
static Cpx det3_quads(const Quad &P0, const Quad &P1, const Quad &P2, mpfr_prec_t p) {
  Cpx m0 = c_sub(c_mul(P1.c1, P2.c0, p), c_mul(P1.c0, P2.c1, p), p);
  Cpx m1 = c_sub(c_mul(P1.c2, P2.c0, p), c_mul(P1.c0, P2.c2, p), p);
  Cpx m2 = c_sub(c_mul(P1.c2, P2.c1, p), c_mul(P1.c1, P2.c2, p), p);
  return c_add(c_sub(c_mul(P0.c2, m0, p), c_mul(P0.c1, m1, p), p), c_mul(P0.c0, m2, p), p);
}
static Quad wronskian(const Quad &P, const Quad &Q, mpfr_prec_t p) {
  Quad H(p);
  H.c2 = c_sub(c_mul(P.c2, Q.c1, p), c_mul(Q.c2, P.c1, p), p);
  H.c1 = c_mul2(c_sub(c_mul(P.c2, Q.c0, p), c_mul(Q.c2, P.c0, p), p), 1, p);
  H.c0 = c_sub(c_mul(P.c1, Q.c0, p), c_mul(Q.c1, P.c0, p), p);
  return H;
}
static void quad_roots(const Quad &Q, Cpx &r1, Cpx &r2, mpfr_prec_t p) {
  Cpx disc = c_sqrt(c_sub(c_mul(Q.c1, Q.c1, p), c_mul2(c_mul(Q.c2, Q.c0, p), 2, p), p), p);
  Cpx two_a = c_mul2(Q.c2, 1, p);
  Cpx nb = c_neg(Q.c1, p);
  r1 = c_div(c_sub(nb, disc, p), two_a, p);
  r2 = c_div(c_add(nb, disc, p), two_a, p);
}
static std::vector<Cpx> poly_mul_c(const std::vector<Cpx> &a, const std::vector<Cpx> &b, mpfr_prec_t p) {
  std::vector<Cpx> res(a.size() + b.size() - 1, Cpx(p));
  for (size_t i = 0; i < a.size(); ++i)
    for (size_t j = 0; j < b.size(); ++j)
      res[i + j] = c_add(res[i + j], c_mul(a[i], b[j], p), p);
  return res;
}

static const int PAIRINGS_15[15][3][2] = {
  {{0,1},{2,3},{4,5}}, {{0,1},{2,4},{3,5}}, {{0,1},{2,5},{3,4}},
  {{0,2},{1,3},{4,5}}, {{0,2},{1,4},{3,5}}, {{0,2},{1,5},{3,4}},
  {{0,3},{1,2},{4,5}}, {{0,3},{1,4},{2,5}}, {{0,3},{1,5},{2,4}},
  {{0,4},{1,2},{3,5}}, {{0,4},{1,3},{2,5}}, {{0,4},{1,5},{2,3}},
  {{0,5},{1,2},{3,4}}, {{0,5},{1,3},{2,4}}, {{0,5},{1,4},{2,3}}
};

static std::vector<Cpx> refine_roots(const long coeffs[7], const std::vector<std::complex<double>> &init_r, mpfr_prec_t target_prec) {
  std::vector<mpfr_prec_t> precs;
  for (mpfr_prec_t p = target_prec; p > 128; p = (p + 1) / 2 + 64) {
    precs.push_back(p);
    if (p <= 256) break;
  }
  precs.push_back(128);
  std::reverse(precs.begin(), precs.end());

  std::vector<Cpx> rs;
  for (int i = 0; i < 6; ++i) rs.push_back(c_from_d(init_r[i].real(), init_r[i].imag(), 128));

  for (mpfr_prec_t p : precs) {
    for (int i = 0; i < 6; ++i) rs[i] = c_set_p(rs[i], p);
    int n_iter = (p == 128) ? 8 : 2;
    for (int it = 0; it < n_iter; ++it) {
      for (int i = 0; i < 6; ++i) {
        Cpx val = c_from_si(coeffs[0], p);
        Cpx der = c_from_si(0, p);
        for (int k = 1; k <= 6; ++k) {
          der = c_add(c_mul(der, rs[i], p), val, p);
          val = c_add(c_mul(val, rs[i], p), c_from_si(coeffs[k], p), p);
        }
        rs[i] = c_sub(rs[i], c_div(val, der, p), p);
      }
    }
  }
  std::sort(rs.begin(), rs.end(), [](const Cpx &a, const Cpx &b) {
    auto da = a.to_d(), db = b.to_d();
    if (std::abs(da.real() - db.real()) > 1e-6) return da.real() < db.real();
    return da.imag() < db.imag();
  });
  return rs;
}

struct RichelotStep {
  Cpx c_val;
  Quad G[3], H[3];
  Cpx D, c_next;
  std::vector<Cpx> f_poly;
  double log10_gap_after;
};

struct RichelotChain {
  std::vector<RichelotStep> steps;
  Cpx zs[3], c_N, per[3][2];
};

static RichelotChain build_richelot_chain(
    const Cpx init_pairs[3][2], long c_lead, int target_dps, mpfr_prec_t prec, bool keep_steps) {
  RichelotChain ch;
  Cpx cur[3][2];
  for (int i = 0; i < 3; ++i) {
    cur[i][0] = c_set_p(init_pairs[i][0], prec);
    cur[i][1] = c_set_p(init_pairs[i][1], prec);
  }
  Cpx c_val = c_from_si(c_lead, prec);

  for (int iter = 0; iter < 40; ++iter) {
    Quad P[3], H[3];
    for (int i = 0; i < 3; ++i) P[i] = quad_from_roots(cur[i][0], cur[i][1], prec);
    Cpx D = det3_quads(P[0], P[1], P[2], prec);
    H[0] = wronskian(P[1], P[2], prec);
    H[1] = wronskian(P[2], P[0], prec);
    H[2] = wronskian(P[0], P[1], prec);

    Cpx prod_h2 = c_mul(c_mul(H[0].c2, H[1].c2, prec), H[2].c2, prec);
    Cpx c_next = c_neg(c_mul2(c_div(c_mul(c_val, prod_h2, prec), D, prec), -2, prec), prec);

    Cpx all6[6];
    for (int i = 0; i < 3; ++i) quad_roots(H[i], all6[2 * i], all6[2 * i + 1], prec);

    mpfr_t dist[6][6], best_cost, cost;
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) mpfr_init2(dist[i][j], 128);
    mpfr_init2(best_cost, 128); mpfr_init2(cost, 128);

    for (int i = 0; i < 6; ++i) {
      for (int j = i + 1; j < 6; ++j) {
        mpc_t d_full; mpc_init2(d_full, prec);
        mpc_sub(d_full, all6[i].v, all6[j].v, MPC_RNDNN);
        mpc_abs(dist[i][j], d_full, MPFR_RNDN);
        mpfr_set(dist[j][i], dist[i][j], MPFR_RNDN);
        mpc_clear(d_full);
      }
    }
    int best_p = 0;
    for (int p = 0; p < 15; ++p) {
      mpfr_set_ui(cost, 0, MPFR_RNDN);
      for (int k = 0; k < 3; ++k)
        mpfr_add(cost, cost, dist[PAIRINGS_15[p][k][0]][PAIRINGS_15[p][k][1]], MPFR_RNDN);
      if (p == 0 || mpfr_cmp(cost, best_cost) < 0) {
        mpfr_set(best_cost, cost, MPFR_RNDN);
        best_p = p;
      }
    }
    double log10_gap = fr_log10_abs(best_cost);
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) mpfr_clear(dist[i][j]);
    mpfr_clear(best_cost); mpfr_clear(cost);

    if (keep_steps) {
      RichelotStep st;
      st.c_val = c_val;
      for (int i = 0; i < 3; ++i) { st.G[i] = P[i]; st.H[i] = H[i]; }
      st.D = D; st.c_next = c_next;
      std::vector<Cpx> g0 = {P[0].c2, P[0].c1, P[0].c0};
      std::vector<Cpx> g1 = {P[1].c2, P[1].c1, P[1].c0};
      std::vector<Cpx> g2 = {P[2].c2, P[2].c1, P[2].c0};
      auto g012 = poly_mul_c(poly_mul_c(g0, g1, prec), g2, prec);
      st.f_poly.resize(7);
      for (int k = 0; k < 7; ++k) st.f_poly[k] = c_mul(c_val, g012[k], prec);
      st.log10_gap_after = log10_gap;
      ch.steps.push_back(std::move(st));
    }

    c_val = c_next;
    for (int i = 0; i < 3; ++i) {
      cur[i][0] = all6[PAIRINGS_15[best_p][i][0]];
      cur[i][1] = all6[PAIRINGS_15[best_p][i][1]];
    }
    if (log10_gap < -(target_dps + 40)) break;
  }

  ch.c_N = c_val;
  for (int i = 0; i < 3; ++i) ch.zs[i] = c_mul2(c_add(cur[i][0], cur[i][1], prec), -1, prec);

  Cpx sc = c_sqrt(ch.c_N, prec);
  mpfr_t pi2; mpfr_init2(pi2, prec);
  mpfr_const_pi(pi2, MPFR_RNDN);
  mpfr_mul_2si(pi2, pi2, 1, MPFR_RNDN);
  Cpx two_pi_i(prec);
  mpfr_set_si(two_pi_i.v->re, 0, MPFR_RNDN);
  mpfr_set(two_pi_i.v->im, pi2, MPFR_RNDN);
  mpfr_clear(pi2);

  for (int j = 0; j < 3; ++j) {
    Cpx d = c_mul(sc, c_mul(c_sub(ch.zs[j], ch.zs[(j + 1) % 3], prec),
                            c_sub(ch.zs[j], ch.zs[(j + 2) % 3], prec), prec), prec);
    ch.per[j][0] = c_div(two_pi_i, d, prec);
    ch.per[j][1] = c_mul(ch.zs[j], ch.per[j][0], prec);
  }
  return ch;
}

static void invert_deg_aj_pm(
    const Cpx &I0, const Cpx &I1, const Cpx zs[3], const Cpx &c_N, mpfr_prec_t p,
    Cpx &x1, Cpx &y1, Cpx &x2, Cpx &y2) {
  Cpx z0 = c_set_p(zs[0], p), z1 = c_set_p(zs[1], p), z2 = c_set_p(zs[2], p);
  Cpx sc = c_sqrt(c_set_p(c_N, p), p);
  Cpx z01 = c_sub(z0, z1, p), z02 = c_sub(z0, z2, p), z12 = c_sub(z1, z2, p);
  Cpx d0 = c_mul(sc, c_mul(z01, z02, p), p);
  Cpx d1 = c_mul(sc, c_mul(c_neg(z01, p), z12, p), p);
  Cpx z10 = c_neg(z01, p);
  Cpx L0 = c_div(c_mul(d0, c_sub(c_mul(z1, I0, p), I1, p), p), z10, p);
  Cpx L1 = c_div(c_mul(d1, c_sub(I1, c_mul(z0, I0, p), p), p), z10, p);
  Cpx u0 = c_exp(L0, p), u1 = c_exp(L1, p);
  Cpx one = c_from_si(1, p);
  Cpx ba = c_div(z01, z12, p);
  Cpx w2 = c_div(c_mul(ba, c_sub(u1, one, p), p), c_sub(u0, u1, p), p);
  Cpx w1 = c_mul(u0, w2, p);
  x1 = c_div(c_sub(z0, c_mul(w1, z2, p), p), c_sub(one, w1, p), p);
  x2 = c_div(c_sub(z0, c_mul(w2, z2, p), p), c_sub(one, w2, p), p);
  y1 = c_mul(sc, c_mul(c_sub(x1, z0, p), c_mul(c_sub(x1, z1, p), c_sub(x1, z2, p), p), p), p);
  y2 = c_neg(c_mul(sc, c_mul(c_sub(x2, z0, p), c_mul(c_sub(x2, z1, p), c_sub(x2, z2, p), p), p), p), p);
}

static void cantor_add_2x2(
    const Cpx &a1, const Cpx &b1, const Cpx &p1, const Cpx &q1,
    const Cpx &a2, const Cpx &b2, const Cpx &p2, const Cpx &q2,
    const std::vector<Cpx> &f_poly, mpfr_prec_t p,
    Cpx &un1, Cpx &un0, Cpx &vn1, Cpx &vn0) {
  Cpx A = c_sub(a1, a2, p), B = c_sub(b1, b2, p);
  Cpx B_Aa2 = c_sub(B, c_mul(A, a2, p), p);
  Cpx det = c_add(c_mul(B_Aa2, B, p), c_mul(c_mul(A, A, p), b2, p), p);
  Cpx s1 = c_div(c_neg(A, p), det, p);
  Cpx s0 = c_div(B_Aa2, det, p);
  Cpx dp = c_sub(p2, p1, p), dq = c_sub(q2, q1, p);
  Cpx c2 = c_mul(s1, dp, p);
  Cpx h1 = c_sub(c_add(c_mul(s1, dq, p), c_mul(s0, dp, p), p), c_mul(c2, a2, p), p);
  Cpx h0 = c_sub(c_mul(s0, dq, p), c_mul(c2, b2, p), p);
  Cpx U3 = c_add(a1, a2, p);
  Cpx U2 = c_add(c_add(b1, b2, p), c_mul(a1, a2, p), p);
  Cpx V3 = h1;
  Cpx V2 = c_add(h0, c_mul(a1, h1, p), p);
  Cpx V1 = c_add(p1, c_add(c_mul(a1, h0, p), c_mul(b1, h1, p), p), p);
  Cpx V0 = c_add(q1, c_mul(b1, h0, p), p);

  Cpx f0 = c_set_p(f_poly[0], p), f1 = c_set_p(f_poly[1], p), f2 = c_set_p(f_poly[2], p);
  Cpx D6 = c_sub(f0, c_mul(V3, V3, p), p);
  Cpx D5 = c_sub(f1, c_mul2(c_mul(V3, V2, p), 1, p), p);
  Cpx D4 = c_sub(f2, c_add(c_mul(V2, V2, p), c_mul2(c_mul(V3, V1, p), 1, p), p), p);
  Cpx Q2 = D6;
  Cpx Q1 = c_sub(D5, c_mul(Q2, U3, p), p);
  Cpx Q0 = c_sub(c_sub(D4, c_mul(Q2, U2, p), p), c_mul(Q1, U3, p), p);
  un1 = c_div(Q1, Q2, p);
  un0 = c_div(Q0, Q2, p);
  Cpx un1_sq_m_un0 = c_sub(c_mul(un1, un1, p), un0, p);
  vn1 = c_neg(c_add(c_sub(c_mul(V3, un1_sq_m_un0, p), c_mul(V2, un1, p), p), V1, p), p);
  vn0 = c_neg(c_add(c_sub(c_mul(V3, c_mul(un1, un0, p), p), c_mul(V2, un0, p), p), V0, p), p);
}

static void dual_richelot_step(
    const Cpx &x1_in, const Cpx &y1_in, const Cpx &x2_in, const Cpx &y2_in,
    const RichelotStep &st, mpfr_prec_t p,
    Cpx &x1_out, Cpx &y1_out, Cpx &x2_out, Cpx &y2_out) {
  Cpx cn_half = c_mul2(c_set_p(st.c_val, p), -1, p);
  Quad G0(p), G1(p), H0(p), H1(p);
  G0.c2 = c_set_p(st.G[0].c2, p); G0.c1 = c_set_p(st.G[0].c1, p); G0.c0 = c_set_p(st.G[0].c0, p);
  G1.c2 = c_set_p(st.G[1].c2, p); G1.c1 = c_set_p(st.G[1].c1, p); G1.c0 = c_set_p(st.G[1].c0, p);
  H0.c2 = c_set_p(st.H[0].c2, p); H0.c1 = c_set_p(st.H[0].c1, p); H0.c0 = c_set_p(st.H[0].c0, p);
  H1.c2 = c_set_p(st.H[1].c2, p); H1.c1 = c_set_p(st.H[1].c1, p); H1.c0 = c_set_p(st.H[1].c0, p);

  Cpx ua[2], ub[2], vp[2], vq[2];
  const Cpx *xps[2] = {&x1_in, &x2_in};
  const Cpx *yps[2] = {&y1_in, &y2_in};

  for (int k = 0; k < 2; ++k) {
    const Cpx &xp = *xps[k];
    const Cpx &yp = *yps[k];
    Cpx H0p = quad_eval(H0, xp, p);
    Cpx H1p = quad_eval(H1, xp, p);
    Cpx Q2 = c_add(c_mul(G0.c2, H0p, p), c_mul(G1.c2, H1p, p), p);
    Cpx Q1 = c_add(c_mul(G0.c1, H0p, p), c_mul(G1.c1, H1p, p), p);
    Cpx Q0 = c_add(c_mul(G0.c0, H0p, p), c_mul(G1.c0, H1p, p), p);
    ua[k] = c_div(Q1, Q2, p);
    ub[k] = c_div(Q0, Q2, p);
    Cpx disc = c_sqrt(c_sub(c_mul(ua[k], ua[k], p), c_mul2(ub[k], 2, p), p), p);
    Cpx xa = c_mul2(c_sub(c_neg(ua[k], p), disc, p), -1, p);
    Cpx xb = c_mul2(c_add(c_neg(ua[k], p), disc, p), -1, p);
    Cpx fac = c_div(c_mul(cn_half, H0p, p), yp, p);
    Cpx ya = c_mul(fac, c_mul(quad_eval(G0, xa, p), c_sub(xa, xp, p), p), p);
    Cpx yb = c_mul(fac, c_mul(quad_eval(G0, xb, p), c_sub(xb, xp, p), p), p);
    vp[k] = c_div(c_sub(ya, yb, p), c_sub(xa, xb, p), p);
    vq[k] = c_sub(ya, c_mul(vp[k], xa, p), p);
  }

  Cpx un1(p), un0(p), vn1(p), vn0(p);
  cantor_add_2x2(ua[0], ub[0], vp[0], vq[0], ua[1], ub[1], vp[1], vq[1], st.f_poly, p, un1, un0, vn1, vn0);
  Cpx disc = c_sqrt(c_sub(c_mul(un1, un1, p), c_mul2(un0, 2, p), p), p);
  x1_out = c_mul2(c_sub(c_neg(un1, p), disc, p), -1, p);
  x2_out = c_mul2(c_add(c_neg(un1, p), disc, p), -1, p);
  y1_out = c_add(c_mul(vn1, x1_out, p), vn0, p);
  y2_out = c_add(c_mul(vn1, x2_out, p), vn0, p);
}

static void phi_eval(
    const Cpx &I0, const Cpx &I1, const RichelotChain &ch, mpfr_prec_t p,
    Cpx &x1, Cpx &y1, Cpx &x2, Cpx &y2) {
  double need_log10 = -(p * 0.30103 + 25.0);
  int n_use = (int)ch.steps.size();
  for (int i = 0; i < (int)ch.steps.size(); ++i) {
    if (ch.steps[i].log10_gap_after < need_log10) { n_use = i + 1; break; }
  }
  Cpx zs_use[3], cN_use(p);
  if (n_use == (int)ch.steps.size()) {
    for (int j = 0; j < 3; ++j) zs_use[j] = ch.zs[j];
    cN_use = ch.c_N;
  } else {
    const auto &st_next = ch.steps[n_use];
    for (int j = 0; j < 3; ++j) zs_use[j] = c_mul2(c_neg(st_next.G[j].c1, p), -1, p);
    cN_use = st_next.c_val;
  }
  invert_deg_aj_pm(I0, I1, zs_use, cN_use, p, x1, y1, x2, y2);
  for (int idx = n_use - 1; idx >= 0; --idx) {
    Cpx nx1(p), ny1(p), nx2(p), ny2(p);
    dual_richelot_step(x1, y1, x2, y2, ch.steps[idx], p, nx1, ny1, nx2, ny2);
    x1 = std::move(nx1); y1 = std::move(ny1);
    x2 = std::move(nx2); y2 = std::move(ny2);
  }
}

static void solve_aj_newton(
    const Cpx &x1_star_full, const Cpx &y1_star_full,
    const Cpx &x2_star_full, const Cpx &y2_star_full,
    double seed_I0, double seed_I1, const RichelotChain &ch,
    mpfr_prec_t target_prec, int target_dps,
    mpfr_t out_I0, mpfr_t out_I1, double &final_log10_err) {
  std::vector<mpfr_prec_t> precs;
  for (mpfr_prec_t p = target_prec; p > 256; p = (p + 1) / 2 + 128) {
    precs.push_back(p);
    if (p <= 512) break;
  }
  precs.push_back(256);
  std::reverse(precs.begin(), precs.end());

  Cpx I0 = c_from_d(seed_I0, 0.0, 256);
  Cpx I1 = c_from_d(seed_I1, 0.0, 256);
  {
    Cpx p1x(256), p1y(256), p2x(256), p2y(256);
    phi_eval(I0, I1, ch, 256, p1x, p1y, p2x, p2y);
    auto d1 = x1_star_full.to_d(), d2 = x2_star_full.to_d();
    auto q1 = p1x.to_d(), q2 = p2x.to_d();
    double e_pos = std::min(std::abs(q1 - d1) + std::abs(q2 - d2), std::abs(q1 - d2) + std::abs(q2 - d1));
    Cpx n1x(256), n1y(256), n2x(256), n2y(256);
    phi_eval(c_neg(I0, 256), c_neg(I1, 256), ch, 256, n1x, n1y, n2x, n2y);
    auto r1 = n1x.to_d(), r2 = n2x.to_d();
    double e_neg = std::min(std::abs(r1 - d1) + std::abs(r2 - d2), std::abs(r1 - d2) + std::abs(r2 - d1));
    if (e_neg < e_pos) { I0 = c_neg(I0, 256); I1 = c_neg(I1, 256); }
  }

  final_log10_err = 0.0;
  for (mpfr_prec_t p : precs) {
    I0 = c_set_p(I0, p); I1 = c_set_p(I1, p);
    Cpx x1s = c_set_p(x1_star_full, p), x2s = c_set_p(x2_star_full, p);
    int max_it = (p == 256) ? 5 : ((p == target_prec) ? 3 : 1);
    for (int it = 0; it < max_it; ++it) {
      Cpx p1x(p), p1y(p), p2x(p), p2y(p);
      phi_eval(I0, I1, ch, p, p1x, p1y, p2x, p2y);
      auto d1 = x1s.to_d(), d2 = x2s.to_d();
      auto q1 = p1x.to_d(), q2 = p2x.to_d();
      if (std::abs(q1 - d2) + std::abs(q2 - d1) < std::abs(q1 - d1) + std::abs(q2 - d2)) {
        std::swap(p1x, p2x); std::swap(p1y, p2y);
      }
      Cpx dx1 = c_sub(x1s, p1x, p), dx2 = c_sub(x2s, p2x, p);
      double e = std::max(c_log10_abs(dx1), c_log10_abs(dx2));
      Cpx t1 = c_div(dx1, p1y, p), t2 = c_div(dx2, p2y, p);
      I0 = c_add(I0, c_add(t1, t2, p), p);
      I1 = c_add(I1, c_add(c_mul(p1x, t1, p), c_mul(p2x, t2, p), p), p);
      mpfr_set_si(I0.v->im, 0, MPFR_RNDN);
      mpfr_set_si(I1.v->im, 0, MPFR_RNDN);
      if (p == target_prec) { final_log10_err = e; if (e < -(target_dps + 20)) break; }
      if (p == 256 && e < -55.0) break;
    }
  }
  if (mpfr_get_d(I0.v->re, MPFR_RNDN) * seed_I0 < 0.0 && std::abs(seed_I0) > 1e-6) {
    mpfr_neg(out_I0, I0.v->re, MPFR_RNDN);
    mpfr_neg(out_I1, I1.v->re, MPFR_RNDN);
  } else {
    mpfr_set(out_I0, I0.v->re, MPFR_RNDN);
    mpfr_set(out_I1, I1.v->re, MPFR_RNDN);
  }
}

static void quad_seed_double(const long coeffs[7], double a, double b, double &I0, double &I1) {
  auto f = [&](double t) {
    double v = (double)coeffs[0];
    for (int k = 1; k <= 6; ++k) v = v * t + (double)coeffs[k];
    return v;
  };
  static const double gx[8] = {
    -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
     0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623
  };
  static const double gw[8] = {
    0.10122853629037626, 0.22238103445337447, 0.31370664587788729, 0.36268378337836198,
    0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626
  };
  int np = 64;
  double h = (b - a) / np;
  I0 = 0.0; I1 = 0.0;
  for (int p = 0; p < np; ++p) {
    double x0 = a + p * h, x1 = x0 + h;
    double mid = 0.5 * (x0 + x1), half = 0.5 * (x1 - x0);
    for (int k = 0; k < 8; ++k) {
      double t = mid + half * gx[k];
      double w = gw[k] * half / std::sqrt(f(t));
      I0 += w; I1 += w * t;
    }
  }
}

struct TargetDiv {
  std::string name;
  bool on_tilde;
  long n1, d1, n2, d2;
  bool t1_fifth;
  int y1_sgn, y2_sgn;
  double seed_I0, seed_I1;
};

static void make_t_val(mpfr_t out, long num, long den, bool is_fifth) {
  mpfr_set_si(out, num, MPFR_RNDN);
  if (den != 1) mpfr_div_ui(out, out, (unsigned long)den, MPFR_RNDN);
  if (is_fifth) mpfr_rootn_ui(out, out, 5, MPFR_RNDN);
}

static void eval_poly_fr(mpfr_t out, const long coeffs[7], const mpfr_t x) {
  mpfr_set_si(out, coeffs[0], MPFR_RNDN);
  for (int k = 1; k <= 6; ++k) {
    mpfr_mul(out, out, x, MPFR_RNDN);
    mpfr_add_si(out, out, coeffs[k], MPFR_RNDN);
  }
}

int main(int argc, char **argv) {
  std::string curve = "h2";
  int target_dps = 200;
  std::string out_path = "aj_out.json";

  for (int i = 1; i < argc; ++i) {
    if (std::string(argv[i]) == "--curve" && i + 1 < argc) curve = argv[++i];
    else if (std::string(argv[i]) == "--dps" && i + 1 < argc) target_dps = std::atoi(argv[++i]);
    else if (std::string(argv[i]) == "--out" && i + 1 < argc) out_path = argv[++i];
  }

  mpfr_prec_t work_prec = (mpfr_prec_t)std::ceil((target_dps + 240) * 3.3219280948873626) + 128;
  double t_start = wall_sec();
  std::printf("[AB5-AJ] curve=%s target_dps=%d work_prec=%ld bits threads=%d\n",
              curve.c_str(), target_dps, work_prec, omp_get_max_threads());
  std::fflush(stdout);

  long coeffs[7], coeffs_rev[7];
  std::vector<std::complex<double>> init_r0;
  int pairA[3][2] = {{0,1},{2,3},{4,5}};
  int pairB[3][2] = {{0,3},{1,5},{2,4}};
  double wR1_ref[2], wR2_ref[2];

  if (curve == "h2") {
    long c[7] = {9, 32, 0, -100, 0, 32, 36};
    for (int k = 0; k < 7; ++k) { coeffs[k] = c[k]; coeffs_rev[k] = c[6 - k]; }
    init_r0 = {
      {-2.494391280586025, -1.0392628839208695},
      {-2.494391280586025,  1.0392628839208695},
      {-0.41347781806491024, -0.5024869510648541},
      {-0.41347781806491024,  0.5024869510648541},
      { 1.1300913208731573, -0.12849135379931995},
      { 1.1300913208731573,  0.12849135379931995}
    };
    wR1_ref[0] = 0.40964465870375083; wR1_ref[1] = -0.595843819692942;
    wR2_ref[0] = 0.6494591733604249;  wR2_ref[1] =  0.35865890146109947;
  } else if (curve == "h43") {
    long c[7] = {81, 192, 0, -600, 0, 192, 144};
    for (int k = 0; k < 7; ++k) { coeffs[k] = c[k]; coeffs_rev[k] = c[6 - k]; }
    init_r0 = {
      {-1.8486833858629756, -1.3074668645212975},
      {-1.8486833858629756,  1.3074668645212975},
      {-0.3903131201213578, -0.39898041492323905},
      {-0.3903131201213578,  0.39898041492323905},
      { 1.0538113207991484, -0.05010062944469236},
      { 1.0538113207991484,  0.05010062944469236}
    };
    wR1_ref[0] = 0.1731688647173953; wR1_ref[1] = -0.20046652343122817;
    wR2_ref[0] = 0.33245414007627666; wR2_ref[1] = 0.179887425441387;
  } else {
    std::fprintf(stderr, "Unknown curve: %s (expected h2 or h43)\n", curve.c_str());
    return 1;
  }

  // Stage 1: Refine roots of C0 and C_tilde
  double t1 = wall_sec();
  auto rs0 = refine_roots(coeffs, init_r0, work_prec);
  std::vector<std::complex<double>> init_rtilde;
  for (int i = 0; i < 6; ++i) init_rtilde.push_back(1.0 / init_r0[i]);
  auto rst = refine_roots(coeffs_rev, init_rtilde, work_prec);
  double t_roots = wall_sec() - t1;
  std::printf("[AB5-AJ] Roots refined in %.2fs\n", t_roots); std::fflush(stdout);

  // Stage 2: Build Richelot AGM chains
  double t2 = wall_sec();
  Cpx initA[3][2], initB[3][2], initT[3][2];
  for (int i = 0; i < 3; ++i) {
    initA[i][0] = rs0[pairA[i][0]]; initA[i][1] = rs0[pairA[i][1]];
    initB[i][0] = rs0[pairB[i][0]]; initB[i][1] = rs0[pairB[i][1]];
    initT[i][0] = rst[2 * i];       initT[i][1] = rst[2 * i + 1];
  }
  RichelotChain chA, chB, chT;
  #pragma omp parallel sections
  {
    #pragma omp section
    { chA = build_richelot_chain(initA, coeffs[0], target_dps, work_prec, true); }
    #pragma omp section
    { chB = build_richelot_chain(initB, coeffs[0], target_dps, work_prec, false); }
  }
  chT = build_richelot_chain(initT, coeffs_rev[0], target_dps, work_prec, true);
  double t_agm = wall_sec() - t2;
  std::printf("[AB5-AJ] Richelot AGM chains built in %.2fs (steps: A=%zu, T=%zu)\n",
              t_agm, chA.steps.size(), chT.steps.size());
  std::fflush(stdout);

  // Riemann symmetry check
  int best_iA = 0, best_jA = 1, best_iB = 0, best_jB = 1;
  double best_sym_d = 1e30;
  for (int iA = 0; iA < 3; ++iA) {
    for (int jA = iA + 1; jA < 3; ++jA) {
      auto da00 = chA.per[iA][0].to_d(), da01 = chA.per[jA][0].to_d();
      auto da10 = chA.per[iA][1].to_d(), da11 = chA.per[jA][1].to_d();
      auto ddet = da00 * da11 - da01 * da10;
      if (std::abs(ddet) < 1e-6) continue;
      for (int iB = 0; iB < 3; ++iB) {
        for (int jB = 0; jB < 3; ++jB) {
          if (iB == jB) continue;
          auto db00 = chB.per[iB][0].to_d(), db01 = chB.per[jB][0].to_d();
          auto db10 = chB.per[iB][1].to_d(), db11 = chB.per[jB][1].to_d();
          auto dt01 = (da11 * db01 - da01 * db11) / ddet;
          auto dt10 = (da00 * db10 - da10 * db00) / ddet;
          double s = std::min(std::abs(dt01 - dt10), std::abs(dt01 + dt10));
          if (s < best_sym_d) { best_sym_d = s; best_iA = iA; best_jA = jA; best_iB = iB; best_jB = jB; }
        }
      }
    }
  }
  Cpx a00 = chA.per[best_iA][0], a01 = chA.per[best_jA][0], a10 = chA.per[best_iA][1], a11 = chA.per[best_jA][1];
  Cpx b00 = chB.per[best_iB][0], b01 = chB.per[best_jB][0], b10 = chB.per[best_iB][1], b11 = chB.per[best_jB][1];
  Cpx detA = c_sub(c_mul(a00, a11, work_prec), c_mul(a01, a10, work_prec), work_prec);
  Cpx tau01 = c_div(c_sub(c_mul(a11, b01, work_prec), c_mul(a01, b11, work_prec), work_prec), detA, work_prec);
  Cpx tau10 = c_div(c_sub(c_mul(a00, b10, work_prec), c_mul(a10, b00, work_prec), work_prec), detA, work_prec);
  double riemann_sym_log10 = std::min(c_log10_abs(c_sub(tau01, tau10, work_prec)), c_log10_abs(c_add(tau01, tau10, work_prec)));
  std::printf("[AB5-AJ] Riemann symmetry log10|tau01 +- tau10| = %.2f\n", riemann_sym_log10);

  // Extract wR1, wR2 from Re(perB) or Im(perB)
  mpfr_t wR1[2], wR2[2];
  for (int k = 0; k < 2; ++k) { mpfr_init2(wR1[k], work_prec); mpfr_init2(wR2[k], work_prec); }
  bool found_wR = false;
  for (int use_im = 0; use_im < 2 && !found_wR; ++use_im) {
    double v0[2], v1[2];
    for (int k = 0; k < 2; ++k) {
      auto d0 = chB.per[0][k].to_d(), d1 = chB.per[1][k].to_d();
      v0[k] = use_im ? d0.imag() : d0.real();
      v1[k] = use_im ? d1.imag() : d1.real();
    }
    double det = v0[0] * v1[1] - v0[1] * v1[0];
    if (std::abs(det) < 1e-5) continue;
    double c10 = (wR1_ref[0] * v1[1] - wR1_ref[1] * v1[0]) / det;
    double c11 = (v0[0] * wR1_ref[1] - v0[1] * wR1_ref[0]) / det;
    double c20 = (wR2_ref[0] * v1[1] - wR2_ref[1] * v1[0]) / det;
    double c21 = (v0[0] * wR2_ref[1] - v0[1] * wR2_ref[0]) / det;
    long h10 = std::llround(2.0 * c10), h11 = std::llround(2.0 * c11);
    long h20 = std::llround(2.0 * c20), h21 = std::llround(2.0 * c21);
    if (std::abs(2*c10 - h10) < 1e-6 && std::abs(2*c11 - h11) < 1e-6 &&
        std::abs(2*c20 - h20) < 1e-6 && std::abs(2*c21 - h21) < 1e-6) {
      std::printf("[AB5-AJ] Real periods matched (%s): wR1=(%ld/2,%ld/2), wR2=(%ld/2,%ld/2)\n",
                  use_im ? "Im" : "Re", h10, h11, h20, h21);
      mpfr_t t0, t1; mpfr_init2(t0, work_prec); mpfr_init2(t1, work_prec);
      for (int k = 0; k < 2; ++k) {
        const mpfr_t &p0 = use_im ? chB.per[0][k].v->im : chB.per[0][k].v->re;
        const mpfr_t &p1 = use_im ? chB.per[1][k].v->im : chB.per[1][k].v->re;
        mpfr_mul_si(t0, p0, h10, MPFR_RNDN); mpfr_mul_si(t1, p1, h11, MPFR_RNDN);
        mpfr_add(wR1[k], t0, t1, MPFR_RNDN); mpfr_mul_2si(wR1[k], wR1[k], -1, MPFR_RNDN);
        mpfr_mul_si(t0, p0, h20, MPFR_RNDN); mpfr_mul_si(t1, p1, h21, MPFR_RNDN);
        mpfr_add(wR2[k], t0, t1, MPFR_RNDN); mpfr_mul_2si(wR2[k], wR2[k], -1, MPFR_RNDN);
      }
      mpfr_clear(t0); mpfr_clear(t1);
      found_wR = true;
    }
  }
  if (!found_wR) { std::fprintf(stderr, "ERROR: failed to match wR1, wR2!\n"); return 1; }

  // Stage 3: Build target divisors for Dual-Richelot Analytic-Jacobian Newton
  std::vector<TargetDiv> targets;
  auto add_div = [&](const std::string &name, bool on_tilde,
                     long n1, long d1, bool t1_fifth, int y1_sgn,
                     long n2, long d2, int y2_sgn, double s0, double s1) {
    targets.push_back({name, on_tilde, n1, d1, n2, d2, t1_fifth, y1_sgn, y2_sgn, s0, s1});
  };

  double s0, s1;
  // 0: anch_1 on C_tilde: (1, +) + (0, -) -> int_0^1 du/v
  quad_seed_double(coeffs_rev, 0.0, 1.0, s0, s1);
  add_div("anch_1", true, 1, 1, false, +1, 0, 1, -1, s0, s1);
  // 1: anch_neg on C_tilde: (0, +) + (-1, -) -> int_{-1}^0 du/v
  quad_seed_double(coeffs_rev, -1.0, 0.0, s0, s1);
  add_div("anch_neg", true, 0, 1, false, +1, -1, 1, -1, s0, s1);

  struct PtSpec { const char *name; long n, d; bool fifth; };
  std::vector<PtSpec> pts;
  if (curve == "h2") {
    pts = {
      {"P_2", 2, 1, false}, {"P_m1", -1, 1, false}, {"Plim_pos", 2, 1, true},
      {"P_0", 0, 1, false}, {"P_m2", -2, 1, false}, {"P_m4", -4, 1, false}
    };
  } else {
    pts = {
      {"P_m2", -2, 1, false}, {"P_m1", -1, 1, false}, {"P_2", 2, 1, false}, {"Plim_pos", 4, 3, true},
      {"P_0", 0, 1, false}, {"P_6", 6, 1, false}
    };
  }
  for (auto &pt : pts) {
    double t_val = pt.fifth ? std::pow((double)pt.n / pt.d, 0.2) : ((double)pt.n / pt.d);
    quad_seed_double(coeffs, 1.0, t_val, s0, s1);
    add_div(pt.name, false, pt.n, pt.d, pt.fifth, +1, 1, 1, -1, s0, s1);
  }

  double t3 = wall_sec();
  int n_t = (int)targets.size();
  std::vector<mpfr_t> res_I0(n_t), res_I1(n_t);
  std::vector<double> res_err(n_t, 0.0);
  for (int i = 0; i < n_t; ++i) { mpfr_init2(res_I0[i], work_prec); mpfr_init2(res_I1[i], work_prec); }

  #pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < n_t; ++i) {
    const auto &td = targets[i];
    const long *cf = td.on_tilde ? coeffs_rev : coeffs;
    const RichelotChain &ch = td.on_tilde ? chT : chA;
    mpfr_t t1f, t2f, y1f, y2f;
    mpfr_init2(t1f, work_prec); mpfr_init2(t2f, work_prec);
    mpfr_init2(y1f, work_prec); mpfr_init2(y2f, work_prec);
    make_t_val(t1f, td.n1, td.d1, td.t1_fifth);
    make_t_val(t2f, td.n2, td.d2, false);
    eval_poly_fr(y1f, cf, t1f); mpfr_sqrt(y1f, y1f, MPFR_RNDN);
    if (td.y1_sgn < 0) mpfr_neg(y1f, y1f, MPFR_RNDN);
    eval_poly_fr(y2f, cf, t2f); mpfr_sqrt(y2f, y2f, MPFR_RNDN);
    if (td.y2_sgn < 0) mpfr_neg(y2f, y2f, MPFR_RNDN);

    Cpx x1s(work_prec), y1s(work_prec), x2s(work_prec), y2s(work_prec);
    mpfr_set(x1s.v->re, t1f, MPFR_RNDN); mpfr_set(y1s.v->re, y1f, MPFR_RNDN);
    mpfr_set(x2s.v->re, t2f, MPFR_RNDN); mpfr_set(y2s.v->re, y2f, MPFR_RNDN);

    double t_div0 = wall_sec();
    solve_aj_newton(x1s, y1s, x2s, y2s, td.seed_I0, td.seed_I1, ch,
                    work_prec, target_dps, res_I0[i], res_I1[i], res_err[i]);
    double dt = wall_sec() - t_div0;
    #pragma omp critical
    {
      std::printf("[AB5-AJ]   %-10s done in %5.2fs | log10(newton_err) = %8.1f | I=(%.12f, %.12f)\n",
                  td.name.c_str(), dt, res_err[i],
                  mpfr_get_d(res_I0[i], MPFR_RNDN), mpfr_get_d(res_I1[i], MPFR_RNDN));
      std::fflush(stdout);
    }
    mpfr_clear(t1f); mpfr_clear(t2f); mpfr_clear(y1f); mpfr_clear(y2f);
  }
  double t_newton = wall_sec() - t3;

  // Assemble z_anch1 = [(1,+)-inf^+], z_inf_diff = [inf^- - inf^+], zB[0..3], zPlim_pos, zPlim_neg
  mpfr_t z_anch1[2], z_inf_diff[2], zB[4][2], zPlim_pos[2], zPlim_neg[2];
  for (int k = 0; k < 2; ++k) {
    mpfr_init2(z_anch1[k], work_prec); mpfr_init2(z_inf_diff[k], work_prec);
    mpfr_init2(zPlim_pos[k], work_prec); mpfr_init2(zPlim_neg[k], work_prec);
    for (int i = 0; i < 4; ++i) mpfr_init2(zB[i][k], work_prec);
  }

  auto find_idx = [&](const std::string &nm) {
    for (int i = 0; i < n_t; ++i) if (targets[i].name == nm) return i;
    return -1;
  };
  auto set_from_anch1 = [&](mpfr_t dst[2], const std::string &nm) {
    int idx = find_idx(nm);
    mpfr_add(dst[0], z_anch1[0], res_I0[idx], MPFR_RNDN);
    mpfr_add(dst[1], z_anch1[1], res_I1[idx], MPFR_RNDN);
  };

  // z_anch1 = (-anch_1_I1, -anch_1_I0)
  mpfr_neg(z_anch1[0], res_I1[0], MPFR_RNDN);
  mpfr_neg(z_anch1[1], res_I0[0], MPFR_RNDN);

  // z_inf_diff = [inf^- - inf^+] = -int_{-inf}^{+inf} omega_+
  //   = -( (-anch_neg_I1, -anch_neg_I0) - I(P_m1) - z_anch1 )
  //   = (anch_neg_I1, anch_neg_I0) + I(P_m1) + z_anch1
  int i_neg = find_idx("anch_neg"), i_m1 = find_idx("P_m1");
  mpfr_add(z_inf_diff[0], res_I1[i_neg], res_I0[i_m1], MPFR_RNDN);
  mpfr_add(z_inf_diff[0], z_inf_diff[0], z_anch1[0], MPFR_RNDN);
  mpfr_add(z_inf_diff[1], res_I0[i_neg], res_I1[i_m1], MPFR_RNDN);
  mpfr_add(z_inf_diff[1], z_inf_diff[1], z_anch1[1], MPFR_RNDN);

  if (curve == "h2") {
    for (int k = 0; k < 2; ++k) mpfr_set(zB[0][k], z_inf_diff[k], MPFR_RNDN);
    set_from_anch1(zB[1], "P_2");
    set_from_anch1(zB[2], "P_m1");
    for (int k = 0; k < 2; ++k) mpfr_set(zB[3][k], z_anch1[k], MPFR_RNDN);
  } else {
    // H_{4/3}: zB[0] = z(G_0) = -0.5 * z_inf_diff - wR1
    for (int k = 0; k < 2; ++k) {
      mpfr_mul_2si(zB[0][k], z_inf_diff[k], -1, MPFR_RNDN);
      mpfr_neg(zB[0][k], zB[0][k], MPFR_RNDN);
      mpfr_sub(zB[0][k], zB[0][k], wR1[k], MPFR_RNDN);
    }
    set_from_anch1(zB[1], "P_m2");
    set_from_anch1(zB[2], "P_m1");
    set_from_anch1(zB[3], "P_2");
  }

  set_from_anch1(zPlim_pos, "Plim_pos");
  for (int k = 0; k < 2; ++k) mpfr_sub(zPlim_neg[k], z_inf_diff[k], zPlim_pos[k], MPFR_RNDN);

  // Exact rational cross-checks!
  struct CheckSpec { std::string name; bool is_anch1; long mw[4]; long per[2]; };
  std::vector<CheckSpec> checks;
  if (curve == "h2") {
    checks = {
      {"P_0",  false, { 2,  0, -2, -2}, { 2, -2}},
      {"P_m2", false, { 0,  2, -1, -1}, { 0, -2}},
      {"P_m4", false, {-1, -1,  2,  4}, {-2,  2}}
    };
  } else {
    checks = {
      {"P_1",  true,  {-3, -1, -2,  0}, {-2, -2}},
      {"P_0",  false, { 2,  2,  2,  0}, { 2,  2}},
      {"P_6",  false, {-2, -2,  1,  1}, {-2,  0}}
    };
  }

  std::vector<std::pair<std::string, double>> check_errs;
  mpfr_t zP[2], pred[2], diff, tmp;
  for (int k = 0; k < 2; ++k) { mpfr_init2(zP[k], work_prec); mpfr_init2(pred[k], work_prec); }
  mpfr_init2(diff, work_prec); mpfr_init2(tmp, work_prec);

  for (const auto &ck : checks) {
    if (ck.is_anch1) { mpfr_set(zP[0], z_anch1[0], MPFR_RNDN); mpfr_set(zP[1], z_anch1[1], MPFR_RNDN); }
    else set_from_anch1(zP, ck.name);
    double worst = -999999.0;
    for (int k = 0; k < 2; ++k) {
      mpfr_set_si(pred[k], 0, MPFR_RNDN);
      for (int j = 0; j < 4; ++j) {
        if (ck.mw[j] != 0) {
          mpfr_mul_si(tmp, zB[j][k], ck.mw[j], MPFR_RNDN);
          mpfr_add(pred[k], pred[k], tmp, MPFR_RNDN);
        }
      }
      if (ck.per[0] != 0) { mpfr_mul_si(tmp, wR1[k], ck.per[0], MPFR_RNDN); mpfr_add(pred[k], pred[k], tmp, MPFR_RNDN); }
      if (ck.per[1] != 0) { mpfr_mul_si(tmp, wR2[k], ck.per[1], MPFR_RNDN); mpfr_add(pred[k], pred[k], tmp, MPFR_RNDN); }
      mpfr_sub(diff, zP[k], pred[k], MPFR_RNDN);
      worst = std::max(worst, fr_log10_abs(diff));
    }
    check_errs.push_back({ck.name, worst});
    std::printf("[AB5-AJ] CROSS-CHECK %-8s: log10|err| = %.2f\n", ck.name.c_str(), worst);
    if (worst > -(target_dps - 5)) {
      std::fprintf(stderr, "FATAL: Cross-check %s FAILED! worst=%.2f\n", ck.name.c_str(), worst);
      return 1;
    }
  }
  for (int k = 0; k < 2; ++k) { mpfr_clear(zP[k]); mpfr_clear(pred[k]); }
  mpfr_clear(diff); mpfr_clear(tmp);

  double total_sec = wall_sec() - t_start;
  long peak_kb = get_peak_rss_kb();
  std::printf("[AB5-AJ] TOTAL %.2fs | peak_rss=%ld KB\n", total_sec, peak_kb);

  std::ofstream out(out_path);
  out << "{\n";
  out << "  \"mission\": \"AB5_Step2B_Richelot_AGM\",\n";
  out << "  \"curve\": \"" << curve << "\",\n";
  out << "  \"target_dps\": " << target_dps << ",\n";
  out << "  \"work_prec_bits\": " << work_prec << ",\n";
  out << "  \"agm_steps_C0\": " << chA.steps.size() << ",\n";
  out << "  \"agm_steps_Ctilde\": " << chT.steps.size() << ",\n";
  out << "  \"riemann_sym_log10\": " << riemann_sym_log10 << ",\n";
  out << "  \"timing_sec\": {\"roots\": " << t_roots << ", \"richelot_agm\": " << t_agm
      << ", \"dual_richelot_newton\": " << t_newton << ", \"total\": " << total_sec << "},\n";
  out << "  \"peak_rss_kb\": " << peak_kb << ",\n";
  out << "  \"crosschecks_log10_err\": {\n";
  for (size_t i = 0; i < check_errs.size(); ++i) {
    out << "    \"" << check_errs[i].first << "\": " << check_errs[i].second
        << (i + 1 < check_errs.size() ? "," : "") << "\n";
  }
  out << "  },\n";
  out << "  \"wR1\": [\"" << fr_to_str(wR1[0], target_dps) << "\", \"" << fr_to_str(wR1[1], target_dps) << "\"],\n";
  out << "  \"wR2\": [\"" << fr_to_str(wR2[0], target_dps) << "\", \"" << fr_to_str(wR2[1], target_dps) << "\"],\n";
  out << "  \"zB\": [\n";
  for (int i = 0; i < 4; ++i) {
    out << "    [\"" << fr_to_str(zB[i][0], target_dps) << "\", \"" << fr_to_str(zB[i][1], target_dps) << "\"]"
        << (i < 3 ? "," : "") << "\n";
  }
  out << "  ],\n";
  out << "  \"z_Plim_pos\": [\"" << fr_to_str(zPlim_pos[0], target_dps) << "\", \"" << fr_to_str(zPlim_pos[1], target_dps) << "\"],\n";
  out << "  \"z_Plim_neg\": [\"" << fr_to_str(zPlim_neg[0], target_dps) << "\", \"" << fr_to_str(zPlim_neg[1], target_dps) << "\"]\n";
  out << "}\n";
  out.close();

  for (int i = 0; i < n_t; ++i) { mpfr_clear(res_I0[i]); mpfr_clear(res_I1[i]); }
  for (int i = 0; i < 4; ++i) for (int k = 0; k < 2; ++k) mpfr_clear(zB[i][k]);
  for (int k = 0; k < 2; ++k) {
    mpfr_clear(wR1[k]); mpfr_clear(wR2[k]);
    mpfr_clear(z_anch1[k]); mpfr_clear(z_inf_diff[k]);
    mpfr_clear(zPlim_pos[k]); mpfr_clear(zPlim_neg[k]);
  }
  return 0;
}
