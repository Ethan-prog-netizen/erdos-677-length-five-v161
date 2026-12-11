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

// Wave v152 Wall-1 Kill Agent W10:
// High-Precision (22,500-Digit) Bost-Mestre Richelot AGM + Dual-Richelot
// Analytic-Jacobian Newton Abel-Jacobi Engine on H_6 and H_{12} (rank 6).
//
// Author: Ethan Cheung (@Ethan-prog-netizen)
// Date: 2026-12-09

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
  mpfr_prec_t prec() const { return v->re->_mpfr_prec; }
  std::complex<double> to_d() const {
    return {mpfr_get_d(v->re, MPFR_RNDN), mpfr_get_d(v->im, MPFR_RNDN)};
  }
};

static inline Cpx c_set_p(const Cpx &a, mpfr_prec_t p) {
  Cpx r(p);
  mpc_set(r.v, a.v, MPC_RNDNN);
  return r;
}
static inline Cpx c_from_d(double re, double im, mpfr_prec_t p) {
  Cpx r(p);
  mpc_set_d_d(r.v, re, im, MPC_RNDNN);
  return r;
}
static inline Cpx c_from_si(long x, mpfr_prec_t p) {
  Cpx r(p);
  mpc_set_si(r.v, x, MPC_RNDNN);
  return r;
}
static inline Cpx c_add(const Cpx &a, const Cpx &b, mpfr_prec_t p) {
  Cpx r(p); mpc_add(r.v, a.v, b.v, MPC_RNDNN); return r;
}
static inline Cpx c_sub(const Cpx &a, const Cpx &b, mpfr_prec_t p) {
  Cpx r(p); mpc_sub(r.v, a.v, b.v, MPC_RNDNN); return r;
}
static inline Cpx c_mul(const Cpx &a, const Cpx &b, mpfr_prec_t p) {
  Cpx r(p); mpc_mul(r.v, a.v, b.v, MPC_RNDNN); return r;
}
static inline Cpx c_div(const Cpx &a, const Cpx &b, mpfr_prec_t p) {
  Cpx r(p); mpc_div(r.v, a.v, b.v, MPC_RNDNN); return r;
}
static inline Cpx c_neg(const Cpx &a, mpfr_prec_t p) {
  Cpx r(p); mpc_neg(r.v, a.v, MPC_RNDNN); return r;
}
static inline Cpx c_sqrt(const Cpx &a, mpfr_prec_t p) {
  Cpx r(p); mpc_sqrt(r.v, a.v, MPC_RNDNN); return r;
}
static inline Cpx c_exp(const Cpx &a, mpfr_prec_t p) {
  Cpx r(p); mpc_exp(r.v, a.v, MPC_RNDNN); return r;
}
static inline Cpx c_mul2(const Cpx &a, long s, mpfr_prec_t p) {
  Cpx r(p);
  mpc_set(r.v, a.v, MPC_RNDNN);
  mpfr_mul_2si(r.v->re, r.v->re, s, MPFR_RNDN);
  mpfr_mul_2si(r.v->im, r.v->im, s, MPFR_RNDN);
  return r;
}
static inline double c_log10_abs(const Cpx &a) {
  mpfr_t ab, lg;
  mpfr_init2(ab, 128); mpfr_init2(lg, 128);
  mpc_abs(ab, a.v, MPFR_RNDN);
  double res = -999999.0;
  if (!mpfr_zero_p(ab)) {
    mpfr_log10(lg, ab, MPFR_RNDN);
    res = mpfr_get_d(lg, MPFR_RNDN);
  }
  mpfr_clear(ab); mpfr_clear(lg);
  return res;
}
static inline double fr_log10_abs(const mpfr_t a) {
  mpfr_t ab, lg;
  mpfr_init2(ab, 128); mpfr_init2(lg, 128);
  mpfr_abs(ab, a, MPFR_RNDN);
  double res = -999999.0;
  if (!mpfr_zero_p(ab)) {
    mpfr_log10(lg, ab, MPFR_RNDN);
    res = mpfr_get_d(lg, MPFR_RNDN);
  }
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
  Cpx s = c_add(r1, r2, p);
  q.c1 = c_neg(s, p);
  q.c0 = c_mul(r1, r2, p);
  return q;
}

static Cpx quad_eval(const Quad &q, const Cpx &x, mpfr_prec_t p) {
  Cpx t = c_mul(q.c2, x, p);
  t = c_add(t, q.c1, p);
  t = c_mul(t, x, p);
  return c_add(t, q.c0, p);
}

static Cpx det3_quads(const Quad &P0, const Quad &P1, const Quad &P2, mpfr_prec_t p) {
  Cpx m0 = c_sub(c_mul(P1.c1, P2.c0, p), c_mul(P1.c0, P2.c1, p), p);
  Cpx m1 = c_sub(c_mul(P1.c2, P2.c0, p), c_mul(P1.c0, P2.c2, p), p);
  Cpx m2 = c_sub(c_mul(P1.c2, P2.c1, p), c_mul(P1.c1, P2.c2, p), p);
  Cpx res = c_mul(P0.c2, m0, p);
  res = c_sub(res, c_mul(P0.c1, m1, p), p);
  res = c_add(res, c_mul(P0.c0, m2, p), p);
  return res;
}

static Quad wronskian(const Quad &P, const Quad &Q, mpfr_prec_t p) {
  Quad H(p);
  H.c2 = c_sub(c_mul(P.c2, Q.c1, p), c_mul(Q.c2, P.c1, p), p);
  H.c1 = c_mul2(c_sub(c_mul(P.c2, Q.c0, p), c_mul(Q.c2, P.c0, p), p), 1, p);
  H.c0 = c_sub(c_mul(P.c1, Q.c0, p), c_mul(Q.c1, P.c0, p), p);
  return H;
}

static void quad_roots(const Quad &Q, Cpx &r1, Cpx &r2, mpfr_prec_t p) {
  Cpx b2 = c_mul(Q.c1, Q.c1, p);
  Cpx ac4 = c_mul2(c_mul(Q.c2, Q.c0, p), 2, p);
  Cpx disc = c_sqrt(c_sub(b2, ac4, p), p);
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

static Cpx poly_eval_c(const std::vector<Cpx> &poly, const Cpx &x, mpfr_prec_t p) {
  Cpx v(p);
  for (const auto &c : poly) {
    v = c_add(c_mul(v, x, p), c, p);
  }
  return v;
}

static const int PAIRINGS_15[15][3][2] = {
  {{0,1},{2,3},{4,5}}, {{0,1},{2,4},{3,5}}, {{0,1},{2,5},{3,4}},
  {{0,2},{1,3},{4,5}}, {{0,2},{1,4},{3,5}}, {{0,2},{1,5},{3,4}},
  {{0,3},{1,2},{4,5}}, {{0,3},{1,4},{2,5}}, {{0,3},{1,5},{2,4}},
  {{0,4},{1,2},{3,5}}, {{0,4},{1,3},{2,5}}, {{0,4},{1,5},{2,3}},
  {{0,5},{1,2},{3,4}}, {{0,5},{1,3},{2,4}}, {{0,5},{1,4},{2,3}}
};

// Refine 6 roots of integer polynomial coeffs[0..6] (deg 6, highest first) by precision doubling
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
  // Sort by (re, im)
  std::sort(rs.begin(), rs.end(), [](const Cpx &a, const Cpx &b) {
    auto da = a.to_d(), db = b.to_d();
    if (std::abs(da.real() - db.real()) > 1e-6) return da.real() < db.real();
    return da.imag() < db.imag();
  });
  return rs;
}

struct RichelotStep {
  Cpx c_val;
  Quad G[3];
  Cpx D;
  Quad H[3];
  Cpx c_next;
  std::vector<Cpx> f_poly; // deg 6: f_poly[0]*x^6 + ... + f_poly[6]
  double log10_gap_after;
};

struct RichelotChain {
  std::vector<RichelotStep> steps;
  Cpx zs[3];
  Cpx c_N;
  Cpx per[3][2]; // residue periods around z_0, z_1, z_2: per[j][0]=w0, per[j][1]=w1
};

static RichelotChain build_richelot_chain(
    const Cpx init_pairs[3][2],
    long c_lead,
    int target_dps,
    mpfr_prec_t prec,
    bool keep_steps) {
  RichelotChain ch;
  Cpx cur[3][2];
  for (int i = 0; i < 3; ++i) {
    cur[i][0] = c_set_p(init_pairs[i][0], prec);
    cur[i][1] = c_set_p(init_pairs[i][1], prec);
  }
  Cpx c_val = c_from_si(c_lead, prec);

  for (int iter = 0; iter < 40; ++iter) {
    Quad P[3];
    for (int i = 0; i < 3; ++i) P[i] = quad_from_roots(cur[i][0], cur[i][1], prec);
    Cpx D = det3_quads(P[0], P[1], P[2], prec);
    Quad H[3];
    H[0] = wronskian(P[1], P[2], prec);
    H[1] = wronskian(P[2], P[0], prec);
    H[2] = wronskian(P[0], P[1], prec);

    // c_next = -c_val * (H0.c2 * H1.c2 * H2.c2) / (4 * D)
    Cpx prod_h2 = c_mul(c_mul(H[0].c2, H[1].c2, prec), H[2].c2, prec);
    Cpx c_next = c_neg(c_mul2(c_div(c_mul(c_val, prod_h2, prec), D, prec), -2, prec), prec);

    Cpx all6[6];
    for (int i = 0; i < 3; ++i) quad_roots(H[i], all6[2 * i], all6[2 * i + 1], prec);

    // Pairwise distances in 128-bit MPFR
    mpfr_t dist[6][6], best_cost, cost;
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) mpfr_init2(dist[i][j], 128);
    mpfr_init2(best_cost, 128); mpfr_init2(cost, 128);

    for (int i = 0; i < 6; ++i) {
      for (int j = i + 1; j < 6; ++j) {
        Cpx diff = c_sub(all6[i], all6[j], 128); // wait: subtract at full prec for tiny gaps!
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
      st.D = D;
      st.c_next = c_next;
      std::vector<Cpx> g0 = {P[0].c2, P[0].c1, P[0].c0};
      std::vector<Cpx> g1 = {P[1].c2, P[1].c1, P[1].c0};
      std::vector<Cpx> g2 = {P[2].c2, P[2].c1, P[2].c0};
      auto g01 = poly_mul_c(g0, g1, prec);
      auto g012 = poly_mul_c(g01, g2, prec);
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
  for (int i = 0; i < 3; ++i) {
    ch.zs[i] = c_mul2(c_add(cur[i][0], cur[i][1], prec), -1, prec);
  }
  // Residue periods: w0 = 2*pi*i / (sqrt(c_N) * prod_{k!=j}(z_j - z_k))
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

// Closed-form Mobius +/- sheet inverse on degenerate curve C_N
static void invert_deg_aj_pm(
    const Cpx &I0, const Cpx &I1,
    const Cpx zs[3], const Cpx &c_N, mpfr_prec_t p,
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

// Closed-form Cantor compose + reduce for two monic quadratics u1=[1,a1,b1], u2=[1,a2,b2]
// and linear v1=[p1,q1], v2=[p2,q2] on deg-6 curve f_poly[0..6]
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

// Evaluate Phi(I0, I1) using the shortest sufficient prefix of `ch` for precision `p`
static void phi_eval(
    const Cpx &I0, const Cpx &I1,
    const RichelotChain &ch, mpfr_prec_t p,
    Cpx &x1, Cpx &y1, Cpx &x2, Cpx &y2) {
  // Find smallest n_steps such that steps[n_steps-1].log10_gap_after < -(p * 0.30103 + 25)
  double need_log10 = -(p * 0.30103 + 25.0);
  int n_use = (int)ch.steps.size();
  for (int i = 0; i < (int)ch.steps.size(); ++i) {
    if (ch.steps[i].log10_gap_after < need_log10) {
      n_use = i + 1;
      break;
    }
  }
  Cpx zs_use[3];
  Cpx cN_use(p);
  if (n_use == (int)ch.steps.size()) {
    for (int j = 0; j < 3; ++j) zs_use[j] = ch.zs[j];
    cN_use = ch.c_N;
  } else {
    // Midpoints of G_j at step n_use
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

// Precision-doubling Analytic-Jacobian Newton solver for AJ( (x1*, y1*) + (x2*, y2*) )
static void solve_aj_newton(
    const Cpx &x1_star_full, const Cpx &y1_star_full,
    const Cpx &x2_star_full, const Cpx &y2_star_full,
    double seed_I0, double seed_I1,
    const RichelotChain &ch,
    mpfr_prec_t target_prec,
    int target_dps,
    mpfr_t out_I0, mpfr_t out_I1,
    double &final_log10_err) {
  std::vector<mpfr_prec_t> precs;
  for (mpfr_prec_t p = target_prec; p > 256; p = (p + 1) / 2 + 128) {
    precs.push_back(p);
    if (p <= 512) break;
  }
  precs.push_back(256);
  std::reverse(precs.begin(), precs.end());

  Cpx I0 = c_from_d(seed_I0, 0.0, 256);
  Cpx I1 = c_from_d(seed_I1, 0.0, 256);

  // Verify sign at 256 bits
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
    if (e_neg < e_pos) {
      I0 = c_neg(I0, 256);
      I1 = c_neg(I1, 256);
    }
  }

  final_log10_err = 0.0;
  for (mpfr_prec_t p : precs) {
    I0 = c_set_p(I0, p);
    I1 = c_set_p(I1, p);
    Cpx x1s = c_set_p(x1_star_full, p);
    Cpx x2s = c_set_p(x2_star_full, p);
    int max_it = (p == 256) ? 5 : ((p == target_prec) ? 3 : 1);
    for (int it = 0; it < max_it; ++it) {
      Cpx p1x(p), p1y(p), p2x(p), p2y(p);
      phi_eval(I0, I1, ch, p, p1x, p1y, p2x, p2y);
      // Match p1, p2 to x1s, x2s by closest x
      auto d1 = x1s.to_d(), d2 = x2s.to_d();
      auto q1 = p1x.to_d(), q2 = p2x.to_d();
      if (std::abs(q1 - d2) + std::abs(q2 - d1) < std::abs(q1 - d1) + std::abs(q2 - d2)) {
        std::swap(p1x, p2x);
        std::swap(p1y, p2y);
      }
      Cpx dx1 = c_sub(x1s, p1x, p);
      Cpx dx2 = c_sub(x2s, p2x, p);
      double e = std::max(c_log10_abs(dx1), c_log10_abs(dx2));
      Cpx t1 = c_div(dx1, p1y, p);
      Cpx t2 = c_div(dx2, p2y, p);
      Cpx dI0 = c_add(t1, t2, p);
      Cpx dI1 = c_add(c_mul(p1x, t1, p), c_mul(p2x, t2, p), p);
      I0 = c_add(I0, dI0, p);
      I1 = c_add(I1, dI1, p);
      // Keep I0, I1 purely real (imaginary part is rounding noise ~ 10^{-p})
      mpfr_set_si(I0.v->im, 0, MPFR_RNDN);
      mpfr_set_si(I1.v->im, 0, MPFR_RNDN);
      if (p == target_prec) {
        final_log10_err = e;
        if (e < -(target_dps + 20)) break;
      }
      if (p == 256 && e < -55.0) break;
    }
  }
  // Check overall sign against seed_I0 (since we want the exact signed integral!)
  if (mpfr_get_d(I0.v->re, MPFR_RNDN) * seed_I0 < 0.0 && std::abs(seed_I0) > 1e-6) {
    mpfr_neg(out_I0, I0.v->re, MPFR_RNDN);
    mpfr_neg(out_I1, I1.v->re, MPFR_RNDN);
  } else {
    mpfr_set(out_I0, I0.v->re, MPFR_RNDN);
    mpfr_set(out_I1, I1.v->re, MPFR_RNDN);
  }
}

// Fast 64-point composite Gauss-Legendre in double for 15-digit seed integrals
static void quad_seed_double(const long coeffs[7], double a, double b, double &I0, double &I1) {
  auto f = [&](double t) {
    double v = (double)coeffs[0];
    for (int k = 1; k <= 6; ++k) v = v * t + (double)coeffs[k];
    return v;
  };
  // 200-panel midpoint/Simpson or 16-panel 8-pt GL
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
      double invy = 1.0 / std::sqrt(f(t));
      double w = gw[k] * half * invy;
      I0 += w;
      I1 += w * t;
    }
  }
}

// Singular endpoint integral int_{r2}^{b} dt/sqrt(f(t)) via t = r2 + u^2
static void quad_seed_from_root_double(const long coeffs[7], double r2, double b, double &I0, double &I1) {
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
  double umax = std::sqrt(b - r2);
  int np = 64;
  double h = umax / np;
  I0 = 0.0; I1 = 0.0;
  for (int p = 0; p < np; ++p) {
    double u0 = p * h, u1 = u0 + h;
    double mid = 0.5 * (u0 + u1), half = 0.5 * (u1 - u0);
    for (int k = 0; k < 8; ++k) {
      double u = mid + half * gx[k];
      double t = r2 + u * u;
      double val = 2.0 * u / std::sqrt(f(t));
      double w = gw[k] * half * val;
      I0 += w;
      I1 += w * t;
    }
  }
}

struct TargetDiv {
  std::string name;
  bool on_tilde;
  double t1_d, t2_d;
  // Exact MPFR t1, t2 (computed at full prec)
  // If is_fifth_root: t1 = (num/den)^(1/5), else t1 = num/den
  long n1, d1, n2, d2;
  bool t1_fifth;
  int y1_sgn, y2_sgn; // +1 or -1
  double seed_I0, seed_I1;
};

static void make_t_val(mpfr_t out, long num, long den, bool is_fifth, mpfr_prec_t prec) {
  mpfr_set_si(out, num, MPFR_RNDN);
  if (den != 1) mpfr_div_ui(out, out, (unsigned long)den, MPFR_RNDN);
  if (is_fifth) mpfr_rootn_ui(out, out, 5, MPFR_RNDN);
}

static void eval_poly_fr(mpfr_t out, const long coeffs[7], const mpfr_t x, mpfr_prec_t prec) {
  mpfr_set_si(out, coeffs[0], MPFR_RNDN);
  for (int k = 1; k <= 6; ++k) {
    mpfr_mul(out, out, x, MPFR_RNDN);
    mpfr_add_si(out, out, coeffs[k], MPFR_RNDN);
  }
}


int main(int argc, char **argv) {
  std::string curve = "h6";
  int target_dps = 650;
  std::string out_path = "test_out.json";

  for (int i = 1; i < argc; ++i) {
    if (std::string(argv[i]) == "--curve" && i + 1 < argc) curve = argv[++i];
    else if (std::string(argv[i]) == "--dps" && i + 1 < argc) target_dps = std::atoi(argv[++i]);
    else if (std::string(argv[i]) == "--out" && i + 1 < argc) out_path = argv[++i];
  }

  mpfr_prec_t work_prec = (mpfr_prec_t)std::ceil((target_dps + 240) * 3.3219280948873626) + 128;
  double t_start = wall_sec();
  std::printf("[W10-AJ] curve=%s target_dps=%d work_prec=%ld bits threads=%d\n",
              curve.c_str(), target_dps, work_prec, omp_get_max_threads());
  std::fflush(stdout);

  long coeffs[7], coeffs_rev[7];
  std::vector<std::complex<double>> init_r0;
  int pairA[3][2], pairB[3][2];
  double wR1_ref[2], wR2_ref[2];

  if (curve == "h6") {
    long c[7] = {9, 96, 0, -300, 0, 96, 324};
    for (int k = 0; k < 7; ++k) { coeffs[k] = c[k]; coeffs_rev[k] = c[6 - k]; }
    init_r0 = {
      {-10.3565127141627293,  0.0},
      { -2.0143887076478371,  0.0},
      { -0.4863994944666406, -0.8103506440147378},
      { -0.4863994944666406,  0.8103506440147378},
      {  1.3385168720385854, -0.3744510139683892},
      {  1.3385168720385854,  0.3744510139683892}
    };
    int pA[3][2] = {{0,1},{2,3},{4,5}};
    int pB[3][2] = {{1,2},{3,4},{5,0}};
    std::memcpy(pairA, pA, sizeof(pairA));
    std::memcpy(pairB, pB, sizeof(pairB));
    wR1_ref[0] =  0.30698499847623385; wR1_ref[1] = -0.55272207497640213;
    wR2_ref[0] =  0.47976493532632706; wR2_ref[1] =  0.32329255243988578;
  } else if (curve == "h12") {
    long c[7] = {9, 192, 0, -600, 0, 192, 1296};
    for (int k = 0; k < 7; ++k) { coeffs[k] = c[k]; coeffs_rev[k] = c[6 - k]; }
    init_r0 = {
      {-21.1848606795222345,  0.0},
      { -2.0210866878858171,  0.0},
      { -0.5409655919742131, -1.0313521224889459},
      { -0.5409655919742131,  1.0313521224889459},
      {  1.4772726090115709, -0.5452449745537515},
      {  1.4772726090115709,  0.5452449745537515}
    };
    int pA[3][2] = {{0,1},{2,3},{4,5}};
    int pB[3][2] = {{1,2},{3,4},{5,0}};
    std::memcpy(pairA, pA, sizeof(pairA));
    std::memcpy(pairB, pB, sizeof(pairB));
    wR1_ref[0] = -0.16580013746322780; wR1_ref[1] =  0.34074515730949021;
    wR2_ref[0] = -0.26393325299148269; wR2_ref[1] = -0.20630643830647519;
  } else {
    std::fprintf(stderr, "Unknown curve: %s\n", curve.c_str());
    return 1;
  }

  // Stage 1: Refine roots of C0 and C_tilde
  double t1 = wall_sec();
  auto rs0 = refine_roots(coeffs, init_r0, work_prec);
  std::vector<std::complex<double>> init_rtilde;
  for (int i = 0; i < 6; ++i) init_rtilde.push_back(1.0 / init_r0[i]);
  auto rst = refine_roots(coeffs_rev, init_rtilde, work_prec);
  double t_roots = wall_sec() - t1;
  std::printf("[W10-AJ] Roots refined in %.2fs\n", t_roots); std::fflush(stdout);

  // Stage 2: Build Richelot AGM chains (A-cycles C0, B-cycles C0, A-cycles C_tilde)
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
  std::printf("[W10-AJ] Richelot AGM chains built in %.2fs (steps: A=%zu, B=%zu, T=%zu)\n",
              t_agm, chA.steps.size(), chB.steps.size(), chT.steps.size());
  std::fflush(stdout);

  // Compute Riemann symmetry |tau_01 +- tau_10|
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
          if (s < best_sym_d) {
            best_sym_d = s;
            best_iA = iA; best_jA = jA; best_iB = iB; best_jB = jB;
          }
        }
      }
    }
  }
  Cpx a00 = chA.per[best_iA][0], a01 = chA.per[best_jA][0], a10 = chA.per[best_iA][1], a11 = chA.per[best_jA][1];
  Cpx b00 = chB.per[best_iB][0], b01 = chB.per[best_jB][0], b10 = chB.per[best_iB][1], b11 = chB.per[best_jB][1];
  Cpx detA = c_sub(c_mul(a00, a11, work_prec), c_mul(a01, a10, work_prec), work_prec);
  Cpx tau01 = c_div(c_sub(c_mul(a11, b01, work_prec), c_mul(a01, b11, work_prec), work_prec), detA, work_prec);
  Cpx tau10 = c_div(c_sub(c_mul(a00, b10, work_prec), c_mul(a10, b00, work_prec), work_prec), detA, work_prec);
  double sym_minus = c_log10_abs(c_sub(tau01, tau10, work_prec));
  double sym_plus  = c_log10_abs(c_add(tau01, tau10, work_prec));
  double riemann_sym_log10 = std::min(sym_minus, sym_plus);
  std::printf("[W10-AJ] Riemann symmetry log10|tau01 +- tau10| = %.2f\n", riemann_sym_log10);

  // Extract wR1, wR2 from Re(perB) or Im(perB) via exact integer half-multiples matched to double ref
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
      std::printf("[W10-AJ] Real periods matched (%s): wR1=(%ld/2,%ld/2), wR2=(%ld/2,%ld/2)\n",
                  use_im ? "Im" : "Re", h10, h11, h20, h21);
      mpfr_t t0, t1; mpfr_init2(t0, work_prec); mpfr_init2(t1, work_prec);
      for (int k = 0; k < 2; ++k) {
        const mpfr_t &p0 = use_im ? chB.per[0][k].v->im : chB.per[0][k].v->re;
        const mpfr_t &p1 = use_im ? chB.per[1][k].v->im : chB.per[1][k].v->re;
        mpfr_mul_si(t0, p0, h10, MPFR_RNDN);
        mpfr_mul_si(t1, p1, h11, MPFR_RNDN);
        mpfr_add(wR1[k], t0, t1, MPFR_RNDN);
        mpfr_mul_2si(wR1[k], wR1[k], -1, MPFR_RNDN);

        mpfr_mul_si(t0, p0, h20, MPFR_RNDN);
        mpfr_mul_si(t1, p1, h21, MPFR_RNDN);
        mpfr_add(wR2[k], t0, t1, MPFR_RNDN);
        mpfr_mul_2si(wR2[k], wR2[k], -1, MPFR_RNDN);
      }
      mpfr_clear(t0); mpfr_clear(t1);
      found_wR = true;
    }
  }
  if (!found_wR) {
    std::fprintf(stderr, "ERROR: failed to match wR1, wR2 from Richelot AGM!\n");
    return 1;
  }

  // Stage 3: Build list of target divisors for Dual-Richelot Analytic-Jacobian Newton
  std::vector<TargetDiv> targets;
  auto add_div = [&](const std::string &name, bool on_tilde,
                     long n1, long d1, bool t1_fifth, int y1_sgn,
                     long n2, long d2, int y2_sgn,
                     double s0, double s1) {
    TargetDiv td;
    td.name = name; td.on_tilde = on_tilde;
    td.n1 = n1; td.d1 = d1; td.t1_fifth = t1_fifth; td.y1_sgn = y1_sgn;
    td.n2 = n2; td.d2 = d2; td.y2_sgn = y2_sgn;
    td.seed_I0 = s0; td.seed_I1 = s1;
    targets.push_back(td);
  };

  double s0, s1;
  // 0: anchor on C_tilde: (1,+) + (0,-) -> int_0^1 du/v
  quad_seed_double(coeffs_rev, 0.0, 1.0, s0, s1);
  add_div("anch_B3", true, 1, 1, false, +1, 0, 1, -1, s0, s1);
  // 1: B1 divisor on C0: (-2, +) + (1, +) -> int_{r2}^{-2} + int_{r2}^{1}
  double r2_d = init_r0[1].real();
  double a0, a1, b0, b1;
  quad_seed_from_root_double(coeffs, r2_d, -2.0, a0, a1);
  quad_seed_from_root_double(coeffs, r2_d,  1.0, b0, b1);
  add_div("div_B1", false, -2, 1, false, +1, 1, 1, +1, a0 + b0, a1 + b1);

  struct PtSpec { const char *name; long n, d; bool fifth; };
  std::vector<PtSpec> pts;
  if (curve == "h6") {
    pts = {
      {"B2", -1, 1, false}, {"B4", -2, 1, false}, {"B5", 2, 1, false}, {"B6", -1, 2, false},
      {"Plim_pos", 6, 1, true},
      {"P_0", 0, 1, false}, {"P_1_2", 1, 2, false}, {"P_4_3", 4, 3, false},
      {"P_6", 6, 1, false}, {"P_7_5", 7, 5, false}
    };
  } else {
    pts = {
      {"B2", -1, 1, false}, {"B4", -2, 1, false}, {"B5", 2, 1, false}, {"B6", -1, 2, false},
      {"Plim_pos", 12, 1, true},
      {"P_0", 0, 1, false}, {"P_1_2", 1, 2, false}, {"P_4", 4, 1, false},
      {"P_m1_7", -1, 7, false}, {"P_8_5", 8, 5, false}, {"P_12", 12, 1, false}
    };
  }
  for (auto &pt : pts) {
    double t_val = pt.fifth ? std::pow((double)pt.n / pt.d, 0.2) : ((double)pt.n / pt.d);
    quad_seed_double(coeffs, 1.0, t_val, s0, s1);
    add_div(pt.name, false, pt.n, pt.d, pt.fifth, +1, 1, 1, -1, s0, s1);
  }

  // Solve all target divisors in parallel!
  double t3 = wall_sec();
  int n_t = (int)targets.size();
  std::vector<mpfr_t> res_I0(n_t), res_I1(n_t);
  std::vector<double> res_err(n_t, 0.0);
  for (int i = 0; i < n_t; ++i) {
    mpfr_init2(res_I0[i], work_prec);
    mpfr_init2(res_I1[i], work_prec);
  }

  #pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < n_t; ++i) {
    const auto &td = targets[i];
    const long *cf = td.on_tilde ? coeffs_rev : coeffs;
    const RichelotChain &ch = td.on_tilde ? chT : chA;
    mpfr_t t1f, t2f, y1f, y2f;
    mpfr_init2(t1f, work_prec); mpfr_init2(t2f, work_prec);
    mpfr_init2(y1f, work_prec); mpfr_init2(y2f, work_prec);
    make_t_val(t1f, td.n1, td.d1, td.t1_fifth, work_prec);
    make_t_val(t2f, td.n2, td.d2, false, work_prec);
    eval_poly_fr(y1f, cf, t1f, work_prec); mpfr_sqrt(y1f, y1f, MPFR_RNDN);
    if (td.y1_sgn < 0) mpfr_neg(y1f, y1f, MPFR_RNDN);
    eval_poly_fr(y2f, cf, t2f, work_prec); mpfr_sqrt(y2f, y2f, MPFR_RNDN);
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
      std::printf("[W10-AJ]   %-10s done in %5.2fs | log10(newton_err) = %8.1f | I=(%.12f, %.12f)\n",
                  td.name.c_str(), dt, res_err[i],
                  mpfr_get_d(res_I0[i], MPFR_RNDN), mpfr_get_d(res_I1[i], MPFR_RNDN));
      std::fflush(stdout);
    }
    mpfr_clear(t1f); mpfr_clear(t2f); mpfr_clear(y1f); mpfr_clear(y2f);
  }
  double t_newton = wall_sec() - t3;

  // Assemble zB[0..5], zPlim_pos, zPlim_neg
  mpfr_t zB[6][2], zPlim[2], zPlimNeg[2];
  for (int i = 0; i < 6; ++i) for (int k = 0; k < 2; ++k) mpfr_init2(zB[i][k], work_prec);
  for (int k = 0; k < 2; ++k) { mpfr_init2(zPlim[k], work_prec); mpfr_init2(zPlimNeg[k], work_prec); }

  // zB3 = (-anch_I1, -anch_I0)
  mpfr_neg(zB[2][0], res_I1[0], MPFR_RNDN);
  mpfr_neg(zB[2][1], res_I0[0], MPFR_RNDN);

  auto find_idx = [&](const std::string &nm) {
    for (int i = 0; i < n_t; ++i) if (targets[i].name == nm) return i;
    return -1;
  };
  auto set_from_B3 = [&](mpfr_t dst[2], const std::string &nm) {
    int idx = find_idx(nm);
    mpfr_add(dst[0], zB[2][0], res_I0[idx], MPFR_RNDN);
    mpfr_add(dst[1], zB[2][1], res_I1[idx], MPFR_RNDN);
  };

  set_from_B3(zB[1], "B2");
  set_from_B3(zB[3], "B4");
  set_from_B3(zB[4], "B5");
  set_from_B3(zB[5], "B6");

  // zB1 = I(div_B1) - I(B4) - 2*zB3
  {
    int i_d1 = find_idx("div_B1"), i_b4 = find_idx("B4");
    mpfr_t tmp; mpfr_init2(tmp, work_prec);
    for (int k = 0; k < 2; ++k) {
      mpfr_sub(zB[0][k], (k == 0 ? res_I0[i_d1] : res_I1[i_d1]),
                         (k == 0 ? res_I0[i_b4] : res_I1[i_b4]), MPFR_RNDN);
      mpfr_mul_2si(tmp, zB[2][k], 1, MPFR_RNDN);
      mpfr_sub(zB[0][k], zB[0][k], tmp, MPFR_RNDN);
    }
    mpfr_clear(tmp);
  }

  set_from_B3(zPlim, "Plim_pos");
  for (int k = 0; k < 2; ++k) {
    mpfr_neg(zPlimNeg[k], zPlim[k], MPFR_RNDN);
    mpfr_sub(zPlimNeg[k], zPlimNeg[k], zB[0][k], MPFR_RNDN);
  }

  // Rational cross-checks
  struct CheckSpec { std::string name; long mw[6]; long per[2]; };
  std::vector<CheckSpec> checks;
  if (curve == "h6") {
    checks = {
      {"P_0",   {-2, -2, -2, 0,  0,  0}, { 1, 0}},
      {"P_1_2", { 0,  2,  2, 1, -1, -1}, { 0, 1}},
      {"P_4_3", {-2, -3, -3, 0,  1,  1}, { 1, 0}},
      {"P_6",   { 0,  1,  1, 1, -1,  0}, { 0, 1}},
      {"P_7_5", { 3,  4,  3, 1, -1,  0}, {-1, 0}}
    };
  } else {
    checks = {
      {"P_0",    {-2, -2, -2,  0,  0,  0}, {-1,  0}},
      {"P_1_2",  {-1,  2,  2, -1, -1, -1}, { 0, -1}},
      {"P_4",    {-1,  0,  2,  0,  0, -1}, { 0, -1}},
      {"P_m1_7", { 2,  2,  4,  1,  1, -1}, { 1,  0}},
      {"P_8_5",  {-2, -1, -2, -1, -1,  0}, {-1,  0}},
      {"P_12",   {-1,  1,  1, -1, -1,  0}, { 0, -1}}
    };
  }

  std::vector<std::pair<std::string, double>> check_errs;
  mpfr_t zP[2], pred[2], diff, tmp;
  for (int k = 0; k < 2; ++k) { mpfr_init2(zP[k], work_prec); mpfr_init2(pred[k], work_prec); }
  mpfr_init2(diff, work_prec); mpfr_init2(tmp, work_prec);

  for (const auto &ck : checks) {
    set_from_B3(zP, ck.name);
    double worst = -999999.0;
    for (int k = 0; k < 2; ++k) {
      mpfr_set_si(pred[k], 0, MPFR_RNDN);
      for (int j = 0; j < 6; ++j) {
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
    std::printf("[W10-AJ] CROSS-CHECK %-8s: log10|err| = %.2f\n", ck.name.c_str(), worst);
  }
  for (int k = 0; k < 2; ++k) { mpfr_clear(zP[k]); mpfr_clear(pred[k]); }
  mpfr_clear(diff); mpfr_clear(tmp);

  double total_sec = wall_sec() - t_start;
  long peak_kb = get_peak_rss_kb();
  std::printf("[W10-AJ] TOTAL %.2fs | peak_rss=%ld KB\n", total_sec, peak_kb);

  // Write JSON output
  std::ofstream out(out_path);
  out << "{\n";
  out << "  \"author\": \"Ethan Cheung (@Ethan-prog-netizen)\",\n";
  out << "  \"date\": \"2026-12-09\",\n";
  out << "  \"curve\": \"" << curve << "\",\n";
  out << "  \"target_dps\": " << target_dps << ",\n";
  out << "  \"work_prec_bits\": " << work_prec << ",\n";
  out << "  \"agm_steps_C0\": " << chA.steps.size() << ",\n";
  out << "  \"agm_steps_Ctilde\": " << chT.steps.size() << ",\n";
  out << "  \"riemann_sym_log10\": " << riemann_sym_log10 << ",\n";
  out << "  \"timing_sec\": {\n";
  out << "    \"roots\": " << t_roots << ",\n";
  out << "    \"richelot_agm\": " << t_agm << ",\n";
  out << "    \"dual_richelot_newton\": " << t_newton << ",\n";
  out << "    \"total\": " << total_sec << "\n";
  out << "  },\n";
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
  for (int i = 0; i < 6; ++i) {
    out << "    [\"" << fr_to_str(zB[i][0], target_dps) << "\", \"" << fr_to_str(zB[i][1], target_dps) << "\"]"
        << (i < 5 ? "," : "") << "\n";
  }
  out << "  ],\n";
  out << "  \"z_Plim_pos\": [\"" << fr_to_str(zPlim[0], target_dps) << "\", \"" << fr_to_str(zPlim[1], target_dps) << "\"],\n";
  out << "  \"z_Plim_neg\": [\"" << fr_to_str(zPlimNeg[0], target_dps) << "\", \"" << fr_to_str(zPlimNeg[1], target_dps) << "\"]\n";
  out << "}\n";
  out.close();

  for (int i = 0; i < n_t; ++i) { mpfr_clear(res_I0[i]); mpfr_clear(res_I1[i]); }
  for (int i = 0; i < 6; ++i) for (int k = 0; k < 2; ++k) mpfr_clear(zB[i][k]);
  for (int k = 0; k < 2; ++k) {
    mpfr_clear(wR1[k]); mpfr_clear(wR2[k]);
    mpfr_clear(zPlim[k]); mpfr_clear(zPlimNeg[k]);
  }
  return 0;
}
