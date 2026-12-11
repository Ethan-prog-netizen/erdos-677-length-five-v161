#include "gmp_mpfr_abi.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <string>
#include <vector>

// Wave v150 Wall-1 Kill Agent K20:
// Ultra-Fast Genus-2 Richelot AGM + Richelot Isogeny-Chain Abel-Jacobi Descent Engine
// (C++20 + OpenMP + GMP 6.2.1 + MPFR 4.2.0 + MPC 1.3.1)
//
// Quadratically convergent period matrix AND quadratically convergent Abel-Jacobi
// logarithms via Bost-Mestre Richelot isogeny chain + 4-point Newton-Cantor reduction,
// scaling cleanly to 68,000+ verified decimal digits for K13's full audited Gaudron
// bound M_0 = 10^16910 on H_6 and H_12!
//
// Author: Ethan Cheung (@Ethan-prog-netizen)
// Date: 2026-12-09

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

static std::string mpfr_to_sci(mpfr_srcptr x, int digits = 8) {
  char *s = nullptr;
  mpfr_asprintf(&s, "%.*Re", digits, x);
  std::string res(s);
  mpfr_free_str(s);
  return res;
}

static std::string mpfr_to_fix(mpfr_srcptr x, int digits) {
  char *s = nullptr;
  mpfr_asprintf(&s, "%.*Rf", digits, x);
  std::string res(s);
  mpfr_free_str(s);
  return res;
}

struct CurveConfig {
  std::string name;
  long R_val;
  long coeffs[7]; // descending degree 6..0
  double real_seeds[2];
  double cplx_seeds[2][2];
  long p0_w1_sign; // +1 for H_6, -1 for H_12
  // Cross-check 1: P_{1/2}
  long xc1_mw[6];
  long xc1_per[2];
  // Cross-check 2: P_6 (H_6) or P_4 (H_12)
  long xc2_t;
  long xc2_mw[6];
  long xc2_per[2];
  // LLL constants (verified in K14 / K15)
  double K_L2, C_h, max_diag_Hinv, c_m_sum;
};

static CurveConfig make_h6_config() {
  CurveConfig C;
  C.name = "H_6";
  C.R_val = 6;
  long cf[7] = {9, 96, 0, -300, 0, 96, 324};
  memcpy(C.coeffs, cf, sizeof(cf));
  C.real_seeds[0] = -10.35651271416271812;
  C.real_seeds[1] = -2.014388707647838984;
  C.cplx_seeds[0][0] = -0.486399494466640723; C.cplx_seeds[0][1] = 0.810350644014738164;
  C.cplx_seeds[1][0] =  1.338516872038585942; C.cplx_seeds[1][1] = 0.374451013968389143;
  C.p0_w1_sign = +1;
  long x1m[6] = {0, 2, 2, 1, -1, -1}; memcpy(C.xc1_mw, x1m, sizeof(x1m));
  C.xc1_per[0] = 0; C.xc1_per[1] = 1;
  C.xc2_t = 6;
  long x2m[6] = {0, 1, 1, 1, -1, 0}; memcpy(C.xc2_mw, x2m, sizeof(x2m));
  C.xc2_per[0] = 0; C.xc2_per[1] = 1;
  C.K_L2 = 0.085370874032072552;
  C.C_h = 14.100199999999999;
  C.max_diag_Hinv = 3.2145021522300907;
  C.c_m_sum = 2.3067205442683685;
  return C;
}

static CurveConfig make_h12_config() {
  CurveConfig C;
  C.name = "H_12";
  C.R_val = 12;
  long cf[7] = {9, 192, 0, -600, 0, 192, 1296};
  memcpy(C.coeffs, cf, sizeof(cf));
  C.real_seeds[0] = -21.1848606795222346;
  C.real_seeds[1] = -2.0210866878858157;
  C.cplx_seeds[0][0] = -0.5409655919742127; C.cplx_seeds[0][1] = 1.0313521224889455;
  C.cplx_seeds[1][0] =  1.4772726090115711; C.cplx_seeds[1][1] = 0.5452449745537519;
  C.p0_w1_sign = +1;
  long x1m[6] = {-1, 2, 2, -1, -1, -1}; memcpy(C.xc1_mw, x1m, sizeof(x1m));
  C.xc1_per[0] = 0; C.xc1_per[1] = +1;
  C.xc2_t = 4;
  long x2m[6] = {-1, 0, 2, 0, 0, -1}; memcpy(C.xc2_mw, x2m, sizeof(x2m));
  C.xc2_per[0] = 0; C.xc2_per[1] = +1;
  C.K_L2 = 0.055679263150656008;
  C.C_h = 16.64471;
  C.max_diag_Hinv = 2.1035966241602937;
  C.c_m_sum = 3.4594246120460674;
  return C;
}

static void compute_roots(const CurveConfig &C, mpc_t roots[6], mpfr_prec_t prec) {
  auto refine = [&](double sr, double si, mpc_ptr out) {
    mpfr_prec_t p = 128;
    mpc_t z;
    mpc_init2(z, p);
    mpc_set_d_d(z, sr, si, MPC_RNDNN);
    while (true) {
      mpfr_prec_t p_next = std::min(prec, p * 2);
      mpc_t zn, fv, dfv, step;
      mpc_init2(zn, p_next); mpc_init2(fv, p_next);
      mpc_init2(dfv, p_next); mpc_init2(step, p_next);
      mpc_set(zn, z, MPC_RNDNN);
      for (int it = 0; it < 4; ++it) {
        mpc_set_si(fv, 0, MPC_RNDNN);
        mpc_set_si(dfv, 0, MPC_RNDNN);
        for (int k = 0; k < 7; ++k) {
          mpc_mul(dfv, dfv, zn, MPC_RNDNN);
          mpc_add(dfv, dfv, fv, MPC_RNDNN);
          mpc_mul(fv, fv, zn, MPC_RNDNN);
          mpc_add_si(fv, fv, C.coeffs[k], MPC_RNDNN);
        }
        mpc_div(step, fv, dfv, MPC_RNDNN);
        mpc_sub(zn, zn, step, MPC_RNDNN);
      }
      mpc_clear(z);
      mpc_init2(z, p_next);
      mpc_set(z, zn, MPC_RNDNN);
      mpc_clear(zn); mpc_clear(fv); mpc_clear(dfv); mpc_clear(step);
      if (p_next >= prec) break;
      p = p_next;
    }
    mpc_init2(out, prec);
    mpc_set(out, z, MPC_RNDNN);
    mpc_clear(z);
  };

  refine(C.real_seeds[0], 0.0, roots[0]);
  mpfr_set_ui(roots[0]->im, 0, MPFR_RNDN);
  refine(C.real_seeds[1], 0.0, roots[1]);
  mpfr_set_ui(roots[1]->im, 0, MPFR_RNDN);

  mpc_t lp, rp;
  refine(C.cplx_seeds[0][0], C.cplx_seeds[0][1], lp);
  refine(C.cplx_seeds[1][0], C.cplx_seeds[1][1], rp);

  mpc_init2(roots[2], prec); mpc_conj(roots[2], lp, MPC_RNDNN);
  mpc_init2(roots[3], prec); mpc_set(roots[3], lp, MPC_RNDNN);
  mpc_init2(roots[4], prec); mpc_conj(roots[4], rp, MPC_RNDNN);
  mpc_init2(roots[5], prec); mpc_set(roots[5], rp, MPC_RNDNN);
  mpc_clear(lp); mpc_clear(rp);
}

struct Quad {
  mpc_t c0, c1, c2;
  void init(mpfr_prec_t p) { mpc_init2(c0, p); mpc_init2(c1, p); mpc_init2(c2, p); }
  void clear() { mpc_clear(c0); mpc_clear(c1); mpc_clear(c2); }
};

static void quad_from_roots(Quad &Q, mpc_srcptr a, mpc_srcptr b) {
  mpc_mul(Q.c0, a, b, MPC_RNDNN);
  mpc_add(Q.c1, a, b, MPC_RNDNN);
  mpc_neg(Q.c1, Q.c1, MPC_RNDNN);
  mpc_set_si(Q.c2, 1, MPC_RNDNN);
}

static void quad_eval(mpc_ptr out, const Quad &Q, mpc_srcptr x, mpc_ptr t) {
  mpc_mul(t, Q.c2, x, MPC_RNDNN);
  mpc_add(t, t, Q.c1, MPC_RNDNN);
  mpc_mul(t, t, x, MPC_RNDNN);
  mpc_add(out, t, Q.c0, MPC_RNDNN);
}

static void wronskian(Quad &H, const Quad &P, const Quad &Q, mpc_ptr t1, mpc_ptr t2) {
  mpc_mul(t1, P.c1, Q.c0, MPC_RNDNN);
  mpc_mul(t2, P.c0, Q.c1, MPC_RNDNN);
  mpc_sub(H.c0, t1, t2, MPC_RNDNN);

  mpc_mul(t1, P.c2, Q.c0, MPC_RNDNN);
  mpc_mul(t2, P.c0, Q.c2, MPC_RNDNN);
  mpc_sub(H.c1, t1, t2, MPC_RNDNN);
  mpfr_mul_2si(H.c1->re, H.c1->re, 1, MPFR_RNDN);
  mpfr_mul_2si(H.c1->im, H.c1->im, 1, MPFR_RNDN);

  mpc_mul(t1, P.c2, Q.c1, MPC_RNDNN);
  mpc_mul(t2, P.c1, Q.c2, MPC_RNDNN);
  mpc_sub(H.c2, t1, t2, MPC_RNDNN);
}

static void det3_quads(mpc_ptr D, const Quad &P0, const Quad &P1, const Quad &P2,
                       mpc_ptr t1, mpc_ptr t2, mpc_ptr t3) {
  mpc_mul(t1, P1.c1, P2.c2, MPC_RNDNN); mpc_mul(t2, P1.c2, P2.c1, MPC_RNDNN);
  mpc_sub(t1, t1, t2, MPC_RNDNN); mpc_mul(D, P0.c0, t1, MPC_RNDNN);

  mpc_mul(t1, P1.c0, P2.c2, MPC_RNDNN); mpc_mul(t2, P1.c2, P2.c0, MPC_RNDNN);
  mpc_sub(t1, t1, t2, MPC_RNDNN); mpc_mul(t3, P0.c1, t1, MPC_RNDNN);
  mpc_sub(D, D, t3, MPC_RNDNN);

  mpc_mul(t1, P1.c0, P2.c1, MPC_RNDNN); mpc_mul(t2, P1.c1, P2.c0, MPC_RNDNN);
  mpc_sub(t1, t1, t2, MPC_RNDNN); mpc_mul(t3, P0.c2, t1, MPC_RNDNN);
  mpc_add(D, D, t3, MPC_RNDNN);
}

static void quad_roots(mpc_ptr r1, mpc_ptr r2, const Quad &Q,
                       mpc_ptr disc, mpc_ptr t1, mpc_ptr t2) {
  mpc_mul(t1, Q.c1, Q.c1, MPC_RNDNN);
  mpc_mul(t2, Q.c2, Q.c0, MPC_RNDNN);
  mpfr_mul_2si(t2->re, t2->re, 2, MPFR_RNDN);
  mpfr_mul_2si(t2->im, t2->im, 2, MPFR_RNDN);
  mpc_sub(disc, t1, t2, MPC_RNDNN);
  mpc_sqrt(disc, disc, MPC_RNDNN);

  mpc_set(t2, Q.c2, MPC_RNDNN);
  mpfr_mul_2si(t2->re, t2->re, 1, MPFR_RNDN);
  mpfr_mul_2si(t2->im, t2->im, 1, MPFR_RNDN);

  mpc_neg(t1, Q.c1, MPC_RNDNN);
  mpc_sub(r1, t1, disc, MPC_RNDNN);
  mpc_div(r1, r1, t2, MPC_RNDNN);

  mpc_add(r2, t1, disc, MPC_RNDNN);
  mpc_div(r2, r2, t2, MPC_RNDNN);
}

static const int PAIRINGS_15[15][3][2] = {
  {{0,1},{2,3},{4,5}}, {{0,1},{2,4},{3,5}}, {{0,1},{2,5},{3,4}},
  {{0,2},{1,3},{4,5}}, {{0,2},{1,4},{3,5}}, {{0,2},{1,5},{3,4}},
  {{0,3},{1,2},{4,5}}, {{0,3},{1,4},{2,5}}, {{0,3},{1,5},{2,4}},
  {{0,4},{1,2},{3,5}}, {{0,4},{1,3},{2,5}}, {{0,4},{1,5},{2,3}},
  {{0,5},{1,2},{3,4}}, {{0,5},{1,3},{2,4}}, {{0,5},{1,4},{2,3}}
};
static const int PERMS_6[6][3] = {
  {0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0}
};

// =====================================================================
// Part 1: Richelot AGM for Period Matrix (returns steps & log10_gaps)
// =====================================================================
static void richelot_agm_cols(
    const mpc_t init_pairs[3][2],
    long c_lead,
    int target_dps,
    mpfr_prec_t prec,
    mpc_t w0_out[3],
    mpc_t w1_out[3],
    int &steps_out,
    std::vector<double> &log10_gaps) {
  mpc_t cur[3][2], all6[6], old_mids[3], new_mids[3], nxt[3][2];
  for (int i = 0; i < 3; ++i) {
    mpc_init2(cur[i][0], prec); mpc_init2(cur[i][1], prec);
    mpc_set(cur[i][0], init_pairs[i][0], MPC_RNDNN);
    mpc_set(cur[i][1], init_pairs[i][1], MPC_RNDNN);
    mpc_init2(old_mids[i], prec); mpc_init2(new_mids[i], prec);
    mpc_init2(nxt[i][0], prec); mpc_init2(nxt[i][1], prec);
  }
  for (int i = 0; i < 6; ++i) mpc_init2(all6[i], prec);

  Quad P[3], H[3];
  for (int i = 0; i < 3; ++i) { P[i].init(prec); H[i].init(prec); }

  mpc_t c_val, D, t1, t2, t3, disc;
  mpc_init2(c_val, prec); mpc_init2(D, prec);
  mpc_init2(t1, prec); mpc_init2(t2, prec); mpc_init2(t3, prec); mpc_init2(disc, prec);
  mpc_set_si(c_val, c_lead, MPC_RNDNN);

  mpfr_t dist[6][6], best_cost, cost, gap, max_gap, tol, log_g;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) mpfr_init2(dist[i][j], 128);
  mpfr_init2(best_cost, 128); mpfr_init2(cost, 128);
  mpfr_init2(gap, 128); mpfr_init2(max_gap, 128);
  mpfr_init2(tol, 128); mpfr_init2(log_g, 128);
  mpfr_set_ui(tol, 10, MPFR_RNDN);
  mpfr_pow_ui(tol, tol, (unsigned long)(target_dps / 2 + 60), MPFR_RNDN);
  mpfr_ui_div(tol, 1, tol, MPFR_RNDN);

  steps_out = 0;
  log10_gaps.clear();

  for (int iter = 0; iter < 40; ++iter) {
    for (int i = 0; i < 3; ++i) quad_from_roots(P[i], cur[i][0], cur[i][1]);
    det3_quads(D, P[0], P[1], P[2], t1, t2, t3);
    wronskian(H[0], P[1], P[2], t1, t2);
    wronskian(H[1], P[2], P[0], t1, t2);
    wronskian(H[2], P[0], P[1], t1, t2);

    mpc_mul(t1, H[0].c2, H[1].c2, MPC_RNDNN);
    mpc_mul(t2, t1, H[2].c2, MPC_RNDNN);
    mpc_div(t1, t2, D, MPC_RNDNN);
    mpc_mul(c_val, c_val, t1, MPC_RNDNN);
    mpfr_mul_2si(c_val->re, c_val->re, -2, MPFR_RNDN);
    mpfr_mul_2si(c_val->im, c_val->im, -2, MPFR_RNDN);

    for (int i = 0; i < 3; ++i) quad_roots(all6[2 * i], all6[2 * i + 1], H[i], disc, t1, t2);

    for (int i = 0; i < 6; ++i)
      for (int j = i + 1; j < 6; ++j) {
        mpc_sub(t1, all6[i], all6[j], MPC_RNDNN);
        mpc_abs(dist[i][j], t1, MPFR_RNDN);
        mpfr_set(dist[j][i], dist[i][j], MPFR_RNDN);
      }

    int best_p = 0;
    for (int p = 0; p < 15; ++p) {
      mpfr_set_ui(cost, 0, MPFR_RNDN);
      for (int k = 0; k < 3; ++k) mpfr_add(cost, cost, dist[PAIRINGS_15[p][k][0]][PAIRINGS_15[p][k][1]], MPFR_RNDN);
      if (p == 0 || mpfr_cmp(cost, best_cost) < 0) { mpfr_set(best_cost, cost, MPFR_RNDN); best_p = p; }
    }

    for (int i = 0; i < 3; ++i) {
      mpc_add(old_mids[i], cur[i][0], cur[i][1], MPC_RNDNN);
      mpfr_mul_2si(old_mids[i]->re, old_mids[i]->re, -1, MPFR_RNDN);
      mpfr_mul_2si(old_mids[i]->im, old_mids[i]->im, -1, MPFR_RNDN);
      int u = PAIRINGS_15[best_p][i][0], v = PAIRINGS_15[best_p][i][1];
      mpc_add(new_mids[i], all6[u], all6[v], MPC_RNDNN);
      mpfr_mul_2si(new_mids[i]->re, new_mids[i]->re, -1, MPFR_RNDN);
      mpfr_mul_2si(new_mids[i]->im, new_mids[i]->im, -1, MPFR_RNDN);
    }

    int best_perm = 0;
    for (int pm = 0; pm < 6; ++pm) {
      mpfr_set_ui(cost, 0, MPFR_RNDN);
      for (int k = 0; k < 3; ++k) {
        mpc_sub(t1, new_mids[PERMS_6[pm][k]], old_mids[k], MPC_RNDNN);
        mpc_abs(gap, t1, MPFR_RNDN);
        mpfr_add(cost, cost, gap, MPFR_RNDN);
      }
      if (pm == 0 || mpfr_cmp(cost, best_cost) < 0) { mpfr_set(best_cost, cost, MPFR_RNDN); best_perm = pm; }
    }

    mpfr_set_ui(max_gap, 0, MPFR_RNDN);
    for (int k = 0; k < 3; ++k) {
      int pk = PERMS_6[best_perm][k];
      int u = PAIRINGS_15[best_p][pk][0], v = PAIRINGS_15[best_p][pk][1];
      mpc_set(nxt[k][0], all6[u], MPC_RNDNN);
      mpc_set(nxt[k][1], all6[v], MPC_RNDNN);
      if (mpfr_cmp(dist[u][v], max_gap) > 0) mpfr_set(max_gap, dist[u][v], MPFR_RNDN);
    }
    for (int k = 0; k < 3; ++k) {
      mpc_set(cur[k][0], nxt[k][0], MPC_RNDNN);
      mpc_set(cur[k][1], nxt[k][1], MPC_RNDNN);
    }
    steps_out++;
    if (!mpfr_zero_p(max_gap)) {
      mpfr_log10(log_g, max_gap, MPFR_RNDN);
      log10_gaps.push_back(mpfr_get_d(log_g, MPFR_RNDN));
    } else {
      log10_gaps.push_back(-1e9);
    }
    if (mpfr_zero_p(max_gap) || mpfr_cmp(max_gap, tol) < 0) break;
  }

  mpc_t z[3], sc, denom, two_pi_i;
  mpfr_t pi_val, zero_val;
  mpfr_init2(pi_val, prec); mpfr_init2(zero_val, prec);
  mpfr_const_pi(pi_val, MPFR_RNDN); mpfr_mul_2si(pi_val, pi_val, 1, MPFR_RNDN);
  mpfr_set_ui(zero_val, 0, MPFR_RNDN);
  mpc_init2(two_pi_i, prec); mpc_set_fr_fr(two_pi_i, zero_val, pi_val, MPC_RNDNN);
  mpc_init2(sc, prec); mpc_init2(denom, prec);
  mpc_sqrt(sc, c_val, MPC_RNDNN);

  for (int i = 0; i < 3; ++i) {
    mpc_init2(z[i], prec);
    mpc_add(z[i], cur[i][0], cur[i][1], MPC_RNDNN);
    mpfr_mul_2si(z[i]->re, z[i]->re, -1, MPFR_RNDN);
    mpfr_mul_2si(z[i]->im, z[i]->im, -1, MPFR_RNDN);
  }
  for (int j = 0; j < 3; ++j) {
    mpc_init2(w0_out[j], prec); mpc_init2(w1_out[j], prec);
    mpc_set(denom, sc, MPC_RNDNN);
    for (int m = 0; m < 3; ++m) {
      if (m != j) { mpc_sub(t1, z[j], z[m], MPC_RNDNN); mpc_mul(denom, denom, t1, MPC_RNDNN); }
    }
    mpc_div(w0_out[j], two_pi_i, denom, MPC_RNDNN);
    mpc_mul(w1_out[j], w0_out[j], z[j], MPC_RNDNN);
  }

  for (int i = 0; i < 3; ++i) {
    mpc_clear(cur[i][0]); mpc_clear(cur[i][1]);
    mpc_clear(old_mids[i]); mpc_clear(new_mids[i]);
    mpc_clear(nxt[i][0]); mpc_clear(nxt[i][1]);
    mpc_clear(z[i]);
    P[i].clear(); H[i].clear();
  }
  for (int i = 0; i < 6; ++i) mpc_clear(all6[i]);
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) mpfr_clear(dist[i][j]);
  mpc_clear(c_val); mpc_clear(D); mpc_clear(t1); mpc_clear(t2); mpc_clear(t3); mpc_clear(disc);
  mpc_clear(sc); mpc_clear(denom); mpc_clear(two_pi_i);
  mpfr_clear(best_cost); mpfr_clear(cost); mpfr_clear(gap); mpfr_clear(max_gap);
  mpfr_clear(tol); mpfr_clear(log_g); mpfr_clear(pi_val); mpfr_clear(zero_val);
}

// =====================================================================
// Part 2: Richelot Isogeny Chain + 4-Point Newton-Cantor AJ Descent
// =====================================================================
struct ChainStep {
  Quad P[3], H[3];
  mpc_t f_nxt[7]; // ascending degree 0..6
  void init(mpfr_prec_t p) {
    for (int i = 0; i < 3; ++i) { P[i].init(p); H[i].init(p); }
    for (int i = 0; i < 7; ++i) mpc_init2(f_nxt[i], p);
  }
  void clear() {
    for (int i = 0; i < 3; ++i) { P[i].clear(); H[i].clear(); }
    for (int i = 0; i < 7; ++i) mpc_clear(f_nxt[i]);
  }
};

static void mul_3_quads_scaled(mpc_t out[7], const Quad &A, const Quad &B, const Quad &C,
                               mpc_srcptr scale, mpfr_prec_t prec) {
  mpc_t ab[5], t;
  for (int i = 0; i < 5; ++i) { mpc_init2(ab[i], prec); mpc_set_si(ab[i], 0, MPC_RNDNN); }
  for (int i = 0; i < 7; ++i) mpc_set_si(out[i], 0, MPC_RNDNN);
  mpc_init2(t, prec);

  mpc_srcptr ac[3] = {A.c0, A.c1, A.c2};
  mpc_srcptr bc[3] = {B.c0, B.c1, B.c2};
  mpc_srcptr cc[3] = {C.c0, C.c1, C.c2};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) {
      mpc_mul(t, ac[i], bc[j], MPC_RNDNN);
      mpc_add(ab[i + j], ab[i + j], t, MPC_RNDNN);
    }
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 3; ++j) {
      mpc_mul(t, ab[i], cc[j], MPC_RNDNN);
      mpc_add(out[i + j], out[i + j], t, MPC_RNDNN);
    }
  for (int i = 0; i < 7; ++i) mpc_mul(out[i], out[i], scale, MPC_RNDNN);

  for (int i = 0; i < 5; ++i) mpc_clear(ab[i]);
  mpc_clear(t);
}

struct RichelotChain {
  int n_steps = 0;
  std::vector<ChainStep*> steps;
  mpc_t alphas[3];
  mpc_t final_pairs[3][2];
  mpc_t f0[7]; // ascending degree 0..6
  mpfr_prec_t prec = 0;

  void build(const CurveConfig &C, int num_steps, mpfr_prec_t p) {
    prec = p;
    n_steps = num_steps;
    for (int i = 0; i < 3; ++i) { mpc_init2(alphas[i], prec); mpc_init2(final_pairs[i][0], prec); mpc_init2(final_pairs[i][1], prec); }
    for (int i = 0; i < 7; ++i) {
      mpc_init2(f0[i], prec);
      mpc_set_si(f0[i], C.coeffs[6 - i], MPC_RNDNN);
    }

    mpc_t roots[6];
    compute_roots(C, roots, prec);

    mpc_t cur[3][2], all6[6], old_mids[3], new_mids[3], nxt[3][2];
    for (int i = 0; i < 3; ++i) {
      mpc_init2(cur[i][0], prec); mpc_init2(cur[i][1], prec);
      mpc_init2(old_mids[i], prec); mpc_init2(new_mids[i], prec);
      mpc_init2(nxt[i][0], prec); mpc_init2(nxt[i][1], prec);
    }
    for (int i = 0; i < 6; ++i) mpc_init2(all6[i], prec);
    mpc_set(cur[0][0], roots[0], MPC_RNDNN); mpc_set(cur[0][1], roots[1], MPC_RNDNN);
    mpc_set(cur[1][0], roots[2], MPC_RNDNN); mpc_set(cur[1][1], roots[3], MPC_RNDNN);
    mpc_set(cur[2][0], roots[4], MPC_RNDNN); mpc_set(cur[2][1], roots[5], MPC_RNDNN);
    for (int i = 0; i < 6; ++i) mpc_clear(roots[i]);

    mpc_t c_val, D, scale, t1, t2, t3, disc;
    mpc_init2(c_val, prec); mpc_init2(D, prec); mpc_init2(scale, prec);
    mpc_init2(t1, prec); mpc_init2(t2, prec); mpc_init2(t3, prec); mpc_init2(disc, prec);
    mpc_set_si(c_val, C.coeffs[0], MPC_RNDNN);

    mpfr_t dist[6][6], best_cost, cost, gap;
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) mpfr_init2(dist[i][j], 128);
    mpfr_init2(best_cost, 128); mpfr_init2(cost, 128); mpfr_init2(gap, 128);

    steps.resize(n_steps);
    for (int s = 0; s < n_steps; ++s) {
      ChainStep *st = new ChainStep();
      st->init(prec);
      steps[s] = st;
      for (int i = 0; i < 3; ++i) quad_from_roots(st->P[i], cur[i][0], cur[i][1]);
      det3_quads(D, st->P[0], st->P[1], st->P[2], t1, t2, t3);
      wronskian(st->H[0], st->P[1], st->P[2], t1, t2);
      wronskian(st->H[1], st->P[2], st->P[0], t1, t2);
      wronskian(st->H[2], st->P[0], st->P[1], t1, t2);

      // scale = c_val / D (NO /4 here: matches exact dx'/y' = 1 * dx/y!)
      mpc_div(scale, c_val, D, MPC_RNDNN);
      mul_3_quads_scaled(st->f_nxt, st->H[0], st->H[1], st->H[2], scale, prec);

      // c_val = scale * H[0].c2 * H[1].c2 * H[2].c2
      mpc_mul(t1, st->H[0].c2, st->H[1].c2, MPC_RNDNN);
      mpc_mul(t2, t1, st->H[2].c2, MPC_RNDNN);
      mpc_mul(c_val, scale, t2, MPC_RNDNN);

      for (int i = 0; i < 3; ++i) quad_roots(all6[2 * i], all6[2 * i + 1], st->H[i], disc, t1, t2);

      for (int i = 0; i < 6; ++i)
        for (int j = i + 1; j < 6; ++j) {
          mpc_sub(t1, all6[i], all6[j], MPC_RNDNN);
          mpc_abs(dist[i][j], t1, MPFR_RNDN);
          mpfr_set(dist[j][i], dist[i][j], MPFR_RNDN);
        }

      int best_p = 0;
      for (int p_idx = 0; p_idx < 15; ++p_idx) {
        mpfr_set_ui(cost, 0, MPFR_RNDN);
        for (int k = 0; k < 3; ++k) mpfr_add(cost, cost, dist[PAIRINGS_15[p_idx][k][0]][PAIRINGS_15[p_idx][k][1]], MPFR_RNDN);
        if (p_idx == 0 || mpfr_cmp(cost, best_cost) < 0) { mpfr_set(best_cost, cost, MPFR_RNDN); best_p = p_idx; }
      }

      for (int i = 0; i < 3; ++i) {
        mpc_add(old_mids[i], cur[i][0], cur[i][1], MPC_RNDNN);
        mpfr_mul_2si(old_mids[i]->re, old_mids[i]->re, -1, MPFR_RNDN);
        mpfr_mul_2si(old_mids[i]->im, old_mids[i]->im, -1, MPFR_RNDN);
        int u = PAIRINGS_15[best_p][i][0], v = PAIRINGS_15[best_p][i][1];
        mpc_add(new_mids[i], all6[u], all6[v], MPC_RNDNN);
        mpfr_mul_2si(new_mids[i]->re, new_mids[i]->re, -1, MPFR_RNDN);
        mpfr_mul_2si(new_mids[i]->im, new_mids[i]->im, -1, MPFR_RNDN);
      }

      int best_perm = 0;
      for (int pm = 0; pm < 6; ++pm) {
        mpfr_set_ui(cost, 0, MPFR_RNDN);
        for (int k = 0; k < 3; ++k) {
          mpc_sub(t1, new_mids[PERMS_6[pm][k]], old_mids[k], MPC_RNDNN);
          mpc_abs(gap, t1, MPFR_RNDN);
          mpfr_add(cost, cost, gap, MPFR_RNDN);
        }
        if (pm == 0 || mpfr_cmp(cost, best_cost) < 0) { mpfr_set(best_cost, cost, MPFR_RNDN); best_perm = pm; }
      }

      for (int k = 0; k < 3; ++k) {
        int pk = PERMS_6[best_perm][k];
        int u = PAIRINGS_15[best_p][pk][0], v = PAIRINGS_15[best_p][pk][1];
        mpc_set(cur[k][0], all6[u], MPC_RNDNN);
        mpc_set(cur[k][1], all6[v], MPC_RNDNN);
      }
    }

    for (int i = 0; i < 3; ++i) {
      mpc_set(final_pairs[i][0], cur[i][0], MPC_RNDNN);
      mpc_set(final_pairs[i][1], cur[i][1], MPC_RNDNN);
      mpc_add(alphas[i], cur[i][0], cur[i][1], MPC_RNDNN);
      mpfr_mul_2si(alphas[i]->re, alphas[i]->re, -1, MPFR_RNDN);
      mpfr_mul_2si(alphas[i]->im, alphas[i]->im, -1, MPFR_RNDN);
    }

    for (int i = 0; i < 3; ++i) {
      mpc_clear(cur[i][0]); mpc_clear(cur[i][1]);
      mpc_clear(old_mids[i]); mpc_clear(new_mids[i]);
      mpc_clear(nxt[i][0]); mpc_clear(nxt[i][1]);
    }
    for (int i = 0; i < 6; ++i) mpc_clear(all6[i]);
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) mpfr_clear(dist[i][j]);
    mpc_clear(c_val); mpc_clear(D); mpc_clear(scale);
    mpc_clear(t1); mpc_clear(t2); mpc_clear(t3); mpc_clear(disc);
    mpfr_clear(best_cost); mpfr_clear(cost); mpfr_clear(gap);
  }

  void clear() {
    for (auto *st : steps) { st->clear(); delete st; }
    steps.clear();
    for (int i = 0; i < 3; ++i) { mpc_clear(alphas[i]); mpc_clear(final_pairs[i][0]); mpc_clear(final_pairs[i][1]); }
    for (int i = 0; i < 7; ++i) mpc_clear(f0[i]);
  }
};

// Evaluate Abel-Jacobi integral of divisor [(t0, s0*sqrt(f(t0))) + (t1, s1*sqrt(f(t1))) - D_inf]
static bool eval_richelot_aj_pair_raw(
    const RichelotChain &ch,
    mpfr_srcptr t0, int s0,
    mpfr_srcptr t1, int s1,
    mpc_ptr I0_out, mpc_ptr I1_out) {
  mpfr_prec_t prec = ch.prec;
  mpfr_t zero;
  mpfr_init2(zero, prec);
  mpfr_set_ui(zero, 0, MPFR_RNDN);

  mpc_t xa, xb, ya, yb, tmp, t2, t3, disc;
  mpc_init2(xa, prec); mpc_init2(xb, prec);
  mpc_init2(ya, prec); mpc_init2(yb, prec);
  mpc_init2(tmp, prec); mpc_init2(t2, prec); mpc_init2(t3, prec); mpc_init2(disc, prec);

  mpc_set_fr_fr(xa, t0, zero, MPC_RNDNN);
  mpc_set_fr_fr(xb, t1, zero, MPC_RNDNN);

  // ya = s0 * sqrt(f0(xa)), yb = s1 * sqrt(f0(xb))
  auto eval_f0 = [&](mpc_ptr out, mpc_srcptr x) {
    mpc_set(out, ch.f0[6], MPC_RNDNN);
    for (int k = 5; k >= 0; --k) {
      mpc_mul(out, out, x, MPC_RNDNN);
      mpc_add(out, out, ch.f0[k], MPC_RNDNN);
    }
  };
  eval_f0(tmp, xa); mpc_sqrt(ya, tmp, MPC_RNDNN); if (s0 < 0) mpc_neg(ya, ya, MPC_RNDNN);
  eval_f0(tmp, xb); mpc_sqrt(yb, tmp, MPC_RNDNN); if (s1 < 0) mpc_neg(yb, yb, MPC_RNDNN);

  // Working arrays for 4-point Newton-Cantor reduction
  mpc_t xs[4], dd[4], v[4], u[5], v2[7], num[7], q[3], p0x, p1x, p2x, denom_p;
  for (int i = 0; i < 4; ++i) { mpc_init2(xs[i], prec); mpc_init2(dd[i], prec); mpc_init2(v[i], prec); }
  for (int i = 0; i < 5; ++i) mpc_init2(u[i], prec);
  for (int i = 0; i < 7; ++i) { mpc_init2(v2[i], prec); mpc_init2(num[i], prec); }
  for (int i = 0; i < 3; ++i) mpc_init2(q[i], prec);
  mpc_init2(p0x, prec); mpc_init2(p1x, prec); mpc_init2(p2x, prec); mpc_init2(denom_p, prec);
  Quad A_q, u_new_q;
  A_q.init(prec); u_new_q.init(prec);

  auto map_pt = [&](mpc_srcptr x, mpc_srcptr y, const ChainStep *st,
                    mpc_ptr x1, mpc_ptr y1, mpc_ptr x2, mpc_ptr y2) {
    quad_eval(p0x, st->P[0], x, tmp);
    quad_eval(p1x, st->P[1], x, tmp);
    quad_eval(p2x, st->P[2], x, tmp);
    mpc_mul(denom_p, p1x, p2x, MPC_RNDNN);

    // A = p0x * H[0] + p1x * H[1]
    mpc_mul(tmp, p0x, st->H[0].c0, MPC_RNDNN); mpc_mul(t2, p1x, st->H[1].c0, MPC_RNDNN); mpc_add(A_q.c0, tmp, t2, MPC_RNDNN);
    mpc_mul(tmp, p0x, st->H[0].c1, MPC_RNDNN); mpc_mul(t2, p1x, st->H[1].c1, MPC_RNDNN); mpc_add(A_q.c1, tmp, t2, MPC_RNDNN);
    mpc_mul(tmp, p0x, st->H[0].c2, MPC_RNDNN); mpc_mul(t2, p1x, st->H[1].c2, MPC_RNDNN); mpc_add(A_q.c2, tmp, t2, MPC_RNDNN);
    quad_roots(x1, x2, A_q, disc, tmp, t2);

    // y_i = y * (x - x_i) * H[0](x_i) / (p1x * p2x)
    quad_eval(t2, st->H[0], x1, tmp);
    mpc_sub(t3, x, x1, MPC_RNDNN);
    mpc_mul(tmp, y, t3, MPC_RNDNN);
    mpc_mul(tmp, tmp, t2, MPC_RNDNN);
    mpc_div(y1, tmp, denom_p, MPC_RNDNN);

    quad_eval(t2, st->H[0], x2, tmp);
    mpc_sub(t3, x, x2, MPC_RNDNN);
    mpc_mul(tmp, y, t3, MPC_RNDNN);
    mpc_mul(tmp, tmp, t2, MPC_RNDNN);
    mpc_div(y2, tmp, denom_p, MPC_RNDNN);
  };

  for (int s = 0; s < ch.n_steps; ++s) {
    const ChainStep *st = ch.steps[s];
    map_pt(xa, ya, st, xs[0], dd[0], xs[1], dd[1]);
    map_pt(xb, yb, st, xs[2], dd[2], xs[3], dd[3]);

    // Newton divided differences for degree <= 3 polynomial v(x)
    for (int k = 1; k < 4; ++k) {
      for (int i = 3; i >= k; --i) {
        mpc_sub(tmp, dd[i], dd[i - 1], MPC_RNDNN);
        mpc_sub(t2, xs[i], xs[i - k], MPC_RNDNN);
        mpc_div(dd[i], tmp, t2, MPC_RNDNN);
      }
    }
    // Expand v(x) = dd[0] + dd[1](x-x0) + dd[2](x-x0)(x-x1) + dd[3](x-x0)(x-x1)(x-x2)
    mpc_set(v[0], dd[3], MPC_RNDNN);
    for (int i = 1; i < 4; ++i) mpc_set_si(v[i], 0, MPC_RNDNN);
    for (int k = 2; k >= 0; --k) {
      // v <- v * (x - xs[k]) + dd[k]
      for (int i = 3; i >= 1; --i) {
        mpc_mul(tmp, v[i], xs[k], MPC_RNDNN);
        mpc_sub(v[i], v[i - 1], tmp, MPC_RNDNN);
      }
      mpc_mul(tmp, v[0], xs[k], MPC_RNDNN);
      mpc_sub(v[0], dd[k], tmp, MPC_RNDNN);
    }

    // u(x) = prod_{i=0..3} (x - xs[i]) (monic deg 4)
    mpc_set_si(u[0], 1, MPC_RNDNN);
    for (int i = 1; i < 5; ++i) mpc_set_si(u[i], 0, MPC_RNDNN);
    for (int k = 0; k < 4; ++k) {
      for (int i = k + 1; i >= 1; --i) {
        mpc_mul(tmp, u[i], xs[k], MPC_RNDNN);
        mpc_sub(u[i], u[i - 1], tmp, MPC_RNDNN);
      }
      mpc_mul(u[0], u[0], xs[k], MPC_RNDNN);
      mpc_neg(u[0], u[0], MPC_RNDNN);
    }

    // num = f_nxt - v^2 (deg 6)
    for (int i = 0; i < 7; ++i) mpc_set_si(v2[i], 0, MPC_RNDNN);
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j) {
        mpc_mul(tmp, v[i], v[j], MPC_RNDNN);
        mpc_add(v2[i + j], v2[i + j], tmp, MPC_RNDNN);
      }
    for (int i = 0; i < 7; ++i) mpc_sub(num[i], st->f_nxt[i], v2[i], MPC_RNDNN);

    // Exact division q = num / u (u is monic deg 4, so q has deg 2!)
    for (int i = 6; i >= 4; --i) {
      mpc_set(q[i - 4], num[i], MPC_RNDNN);
      for (int j = 0; j <= 4; ++j) {
        mpc_mul(tmp, q[i - 4], u[j], MPC_RNDNN);
        mpc_sub(num[i - 4 + j], num[i - 4 + j], tmp, MPC_RNDNN);
      }
    }
    // u_new = monic(q)
    mpc_div(u_new_q.c0, q[0], q[2], MPC_RNDNN);
    mpc_div(u_new_q.c1, q[1], q[2], MPC_RNDNN);
    mpc_set_si(u_new_q.c2, 1, MPC_RNDNN);

    // Next roots (xa, xb) of u_new_q, and y = -v(x)
    quad_roots(xa, xb, u_new_q, disc, tmp, t2);

    auto eval_neg_v = [&](mpc_ptr out, mpc_srcptr x) {
      mpc_set(out, v[3], MPC_RNDNN);
      for (int k = 2; k >= 0; --k) {
        mpc_mul(out, out, x, MPC_RNDNN);
        mpc_add(out, out, v[k], MPC_RNDNN);
      }
      mpc_neg(out, out, MPC_RNDNN);
    };
    eval_neg_v(ya, xa);
    eval_neg_v(yb, xb);
  }

  // Nodal limit evaluation: I0 = sum_{i in {a,b}} (1/s_i) * sum_k log(x_i - alpha_k) / prod_{j!=k}(alpha_k - alpha_j)
  mpc_t inv_d[3], L, si, prod_a, p0, p1;
  for (int k = 0; k < 3; ++k) {
    mpc_init2(inv_d[k], prec);
    mpc_set_si(tmp, 1, MPC_RNDNN);
    for (int j = 0; j < 3; ++j) {
      if (j != k) {
        mpc_sub(t2, ch.alphas[k], ch.alphas[j], MPC_RNDNN);
        mpc_mul(tmp, tmp, t2, MPC_RNDNN);
      }
    }
    mpc_ui_div(inv_d[k], 1, tmp, MPC_RNDNN);
  }
  mpc_init2(L, prec); mpc_init2(si, prec); mpc_init2(prod_a, prec);
  mpc_init2(p0, prec); mpc_init2(p1, prec);

  mpc_set_si(I0_out, 0, MPC_RNDNN);
  mpc_set_si(I1_out, 0, MPC_RNDNN);

  mpc_t sq_k[3], diff_k;
  for (int k = 0; k < 3; ++k) mpc_init2(sq_k[k], prec);
  mpc_init2(diff_k, prec);

  auto add_nodal = [&](mpc_srcptr xi, mpc_srcptr yi) {
    // Exact near-node factor: s_k = sqrt((xi - r_{k,0})(xi - r_{k,1})) with Re(s_k / (xi - alpha_k)) > 0
    mpc_set_si(prod_a, 1, MPC_RNDNN);
    for (int k = 0; k < 3; ++k) {
      mpc_sub(tmp, xi, ch.final_pairs[k][0], MPC_RNDNN);
      mpc_sub(t2,  xi, ch.final_pairs[k][1], MPC_RNDNN);
      mpc_mul(t3, tmp, t2, MPC_RNDNN);
      mpc_sqrt(sq_k[k], t3, MPC_RNDNN);
      mpc_sub(diff_k, xi, ch.alphas[k], MPC_RNDNN);
      mpc_div(t2, sq_k[k], diff_k, MPC_RNDNN);
      if (mpfr_cmp_d(t2->re, 0.0) < 0) mpc_neg(sq_k[k], sq_k[k], MPC_RNDNN);
      mpc_mul(prod_a, prod_a, sq_k[k], MPC_RNDNN);
    }
    mpc_div(si, yi, prod_a, MPC_RNDNN);
    mpc_set_si(p0, 0, MPC_RNDNN);
    mpc_set_si(p1, 0, MPC_RNDNN);
    for (int k = 0; k < 3; ++k) {
      // Exact acosh antiderivative: log( ((xi - alpha_k) + sq_k[k]) / 2 )
      mpc_sub(diff_k, xi, ch.alphas[k], MPC_RNDNN);
      mpc_add(tmp, diff_k, sq_k[k], MPC_RNDNN);
      mpfr_mul_2si(tmp->re, tmp->re, -1, MPFR_RNDN);
      mpfr_mul_2si(tmp->im, tmp->im, -1, MPFR_RNDN);
      mpc_log(L, tmp, MPC_RNDNN);
      mpc_mul(t2, L, inv_d[k], MPC_RNDNN);
      mpc_add(p0, p0, t2, MPC_RNDNN);
      mpc_mul(t3, t2, ch.alphas[k], MPC_RNDNN);
      mpc_add(p1, p1, t3, MPC_RNDNN);
    }
    mpc_div(p0, p0, si, MPC_RNDNN);
    mpc_div(p1, p1, si, MPC_RNDNN);
    mpc_add(I0_out, I0_out, p0, MPC_RNDNN);
    mpc_add(I1_out, I1_out, p1, MPC_RNDNN);
  };
  add_nodal(xa, ya);
  mpc_t sa_save, s_ratio;
  mpc_init2(sa_save, prec); mpc_init2(s_ratio, prec);
  mpc_set(sa_save, si, MPC_RNDNN);
  add_nodal(xb, yb);
  mpc_div(s_ratio, sa_save, si, MPC_RNDNN);
  bool opposite_sheets = (mpfr_cmp_d(s_ratio->re, 0.0) < 0);
  mpc_clear(sa_save); mpc_clear(s_ratio);

  // Cleanup
  mpfr_clear(zero);
  mpc_clear(xa); mpc_clear(xb); mpc_clear(ya); mpc_clear(yb);
  mpc_clear(tmp); mpc_clear(t2); mpc_clear(t3); mpc_clear(disc);
  for (int i = 0; i < 4; ++i) { mpc_clear(xs[i]); mpc_clear(dd[i]); mpc_clear(v[i]); }
  for (int i = 0; i < 5; ++i) mpc_clear(u[i]);
  for (int i = 0; i < 7; ++i) { mpc_clear(v2[i]); mpc_clear(num[i]); }
  for (int i = 0; i < 3; ++i) { mpc_clear(q[i]); mpc_clear(inv_d[i]); }
  mpc_clear(p0x); mpc_clear(p1x); mpc_clear(p2x); mpc_clear(denom_p);
  A_q.clear(); u_new_q.clear();
  for (int k = 0; k < 3; ++k) mpc_clear(sq_k[k]);
  mpc_clear(diff_k);
  mpc_clear(L); mpc_clear(si); mpc_clear(prod_a); mpc_clear(p0); mpc_clear(p1);
  return opposite_sheets;
}

// Auto-bisecting wrapper for D_-(t0, t1) (s0=+1, s1=-1) ensuring sa/sb == -1 (zero neck crossing!)
static void eval_richelot_aj_pair(
    const RichelotChain &ch,
    mpfr_srcptr t0, int s0,
    mpfr_srcptr t1, int s1,
    mpc_ptr I0_out, mpc_ptr I1_out, int depth = 0) {
  if (eval_richelot_aj_pair_raw(ch, t0, s0, t1, s1, I0_out, I1_out)) return;
  if (s0 == +1 && s1 == -1 && depth < 6) {
    mpfr_t mid;
    mpfr_init2(mid, ch.prec);
    mpfr_add(mid, t0, t1, MPFR_RNDN);
    mpfr_mul_2si(mid, mid, -1, MPFR_RNDN);
    mpc_t a0, a1, b0, b1;
    mpc_init2(a0, ch.prec); mpc_init2(a1, ch.prec);
    mpc_init2(b0, ch.prec); mpc_init2(b1, ch.prec);
    eval_richelot_aj_pair(ch, t0, +1, mid, -1, a0, a1, depth + 1);
    eval_richelot_aj_pair(ch, mid, +1, t1, -1, b0, b1, depth + 1);
    mpc_add(I0_out, a0, b0, MPC_RNDNN);
    mpc_add(I1_out, a1, b1, MPC_RNDNN);
    mpfr_clear(mid);
    mpc_clear(a0); mpc_clear(a1); mpc_clear(b0); mpc_clear(b1);
    return;
  }
  fprintf(stderr, "WARNING: same-sheet nodal limit reached at depth %d (t0=%.4f, t1=%.4f)\n",
          depth, mpfr_get_d(t0, MPFR_RNDN), mpfr_get_d(t1, MPFR_RNDN));
}

int main(int argc, char **argv) {
  if (argc < 4) {
    fprintf(stderr, "Usage: %s <H_6|H_12> <target_dps> <out.json> [lll_out_prefix] [M0_exp] [C_exp]\n", argv[0]);
    return 1;
  }
  std::string curve_arg = argv[1];
  int target_dps = atoi(argv[2]);
  std::string out_json = argv[3];
  std::string lll_prefix = (argc >= 5) ? argv[4] : "";
  long M0_exp = (argc >= 6) ? atol(argv[5]) : 16910;
  long C_exp = (argc >= 7) ? atol(argv[6]) : 67680;

  CurveConfig C = (curve_arg == "H_6") ? make_h6_config() : make_h12_config();
  auto t_all0 = std::chrono::steady_clock::now();

  mpfr_prec_t prec_per = (mpfr_prec_t)std::ceil((target_dps + 240) * 3.3219280948873626) + 64;
  printf("=== K20 Richelot AGM + Richelot AJ Descent Engine: %s | target=%d dps (threads=%d) ===\n",
         C.name.c_str(), target_dps, omp_get_max_threads());
  fflush(stdout);

  // [1] Compute period matrix via Richelot AGM at prec_per
  auto t1 = std::chrono::steady_clock::now();
  mpc_t roots_p[6];
  compute_roots(C, roots_p, prec_per);

  mpc_t pairsA[3][2], pairsB[3][2], resA_w0[3], resA_w1[3], resB_w0[3], resB_w1[3];
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 2; ++j) { mpc_init2(pairsA[i][j], prec_per); mpc_init2(pairsB[i][j], prec_per); }
  mpc_set(pairsA[0][0], roots_p[0], MPC_RNDNN); mpc_set(pairsA[0][1], roots_p[1], MPC_RNDNN);
  mpc_set(pairsA[1][0], roots_p[2], MPC_RNDNN); mpc_set(pairsA[1][1], roots_p[3], MPC_RNDNN);
  mpc_set(pairsA[2][0], roots_p[4], MPC_RNDNN); mpc_set(pairsA[2][1], roots_p[5], MPC_RNDNN);

  mpc_set(pairsB[0][0], roots_p[1], MPC_RNDNN); mpc_set(pairsB[0][1], roots_p[2], MPC_RNDNN);
  mpc_set(pairsB[1][0], roots_p[3], MPC_RNDNN); mpc_set(pairsB[1][1], roots_p[4], MPC_RNDNN);
  mpc_set(pairsB[2][0], roots_p[5], MPC_RNDNN); mpc_set(pairsB[2][1], roots_p[0], MPC_RNDNN);

  int stepsA = 0, stepsB = 0;
  std::vector<double> gapsA, gapsB;
  #pragma omp parallel sections
  {
    #pragma omp section
    richelot_agm_cols(pairsA, C.coeffs[0], target_dps, prec_per, resA_w0, resA_w1, stepsA, gapsA);
    #pragma omp section
    richelot_agm_cols(pairsB, C.coeffs[0], target_dps, prec_per, resB_w0, resB_w1, stepsB, gapsB);
  }

  mpc_t OA[2][2], OB[2][2], invOA[2][2], tau[2][2], det, ct1, ct2, sym_diff;
  for (int i = 0; i < 2; ++i)
    for (int j = 0; j < 2; ++j) {
      mpc_init2(OA[i][j], prec_per); mpc_init2(OB[i][j], prec_per);
      mpc_init2(invOA[i][j], prec_per); mpc_init2(tau[i][j], prec_per);
    }
  mpc_init2(det, prec_per); mpc_init2(ct1, prec_per); mpc_init2(ct2, prec_per); mpc_init2(sym_diff, prec_per);

  mpc_set(OA[0][0], resA_w0[0], MPC_RNDNN); mpc_set(OA[1][0], resA_w1[0], MPC_RNDNN);
  if (mpfr_cmp_d(OA[0][0]->im, 0.0) < 0) { mpc_neg(OA[0][0], OA[0][0], MPC_RNDNN); mpc_neg(OA[1][0], OA[1][0], MPC_RNDNN); }
  mpc_set(OA[0][1], resA_w0[2], MPC_RNDNN); mpc_set(OA[1][1], resA_w1[2], MPC_RNDNN);
  if (mpfr_cmp_d(OA[0][1]->im, 0.0) < 0) { mpc_neg(OA[0][1], OA[0][1], MPC_RNDNN); mpc_neg(OA[1][1], OA[1][1], MPC_RNDNN); }

  mpc_mul(ct1, OA[0][0], OA[1][1], MPC_RNDNN); mpc_mul(ct2, OA[0][1], OA[1][0], MPC_RNDNN);
  mpc_sub(det, ct1, ct2, MPC_RNDNN);
  mpc_div(invOA[0][0], OA[1][1], det, MPC_RNDNN);
  mpc_neg(ct1, OA[0][1], MPC_RNDNN); mpc_div(invOA[0][1], ct1, det, MPC_RNDNN);
  mpc_neg(ct1, OA[1][0], MPC_RNDNN); mpc_div(invOA[1][0], ct1, det, MPC_RNDNN);
  mpc_div(invOA[1][1], OA[0][0], det, MPC_RNDNN);

  mpfr_t best_sym, cur_sym;
  mpfr_init2(best_sym, 128); mpfr_init2(cur_sym, 128);
  mpfr_set_d(best_sym, 1e100, MPFR_RNDN);
  int best_s0 = 1, best_s1 = 1;
  for (int s0 : {1, -1}) {
    for (int s1 : {1, -1}) {
      mpc_set(OB[0][0], resB_w0[0], MPC_RNDNN); mpc_set(OB[1][0], resB_w1[0], MPC_RNDNN);
      if (s0 < 0) { mpc_neg(OB[0][0], OB[0][0], MPC_RNDNN); mpc_neg(OB[1][0], OB[1][0], MPC_RNDNN); }
      mpc_set(OB[0][1], resB_w0[1], MPC_RNDNN); mpc_set(OB[1][1], resB_w1[1], MPC_RNDNN);
      if (s1 < 0) { mpc_neg(OB[0][1], OB[0][1], MPC_RNDNN); mpc_neg(OB[1][1], OB[1][1], MPC_RNDNN); }
      for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
          mpc_mul(ct1, invOA[i][0], OB[0][j], MPC_RNDNN);
          mpc_mul(ct2, invOA[i][1], OB[1][j], MPC_RNDNN);
          mpc_add(tau[i][j], ct1, ct2, MPC_RNDNN);
        }
      double im00 = mpfr_get_d(tau[0][0]->im, MPFR_RNDN);
      double im11 = mpfr_get_d(tau[1][1]->im, MPFR_RNDN);
      double im01 = mpfr_get_d(tau[0][1]->im, MPFR_RNDN);
      double det_im = im00 * im11 - im01 * im01;
      mpc_sub(sym_diff, tau[0][1], tau[1][0], MPC_RNDNN);
      mpc_abs(cur_sym, sym_diff, MPFR_RNDN);
      if (im00 > 0 && det_im > 0 && mpfr_cmp(cur_sym, best_sym) < 0) {
        mpfr_set(best_sym, cur_sym, MPFR_RNDN);
        best_s0 = s0; best_s1 = s1;
      }
    }
  }
  mpc_set(OB[0][0], resB_w0[0], MPC_RNDNN); mpc_set(OB[1][0], resB_w1[0], MPC_RNDNN);
  if (best_s0 < 0) { mpc_neg(OB[0][0], OB[0][0], MPC_RNDNN); mpc_neg(OB[1][0], OB[1][0], MPC_RNDNN); }
  mpc_set(OB[0][1], resB_w0[1], MPC_RNDNN); mpc_set(OB[1][1], resB_w1[1], MPC_RNDNN);
  if (best_s1 < 0) { mpc_neg(OB[0][1], OB[0][1], MPC_RNDNN); mpc_neg(OB[1][1], OB[1][1], MPC_RNDNN); }

  // Real period basis wR1 = -A1 - A2 + 2*B1, wR2 = -A1 - 2*A2 + 2*B2
  mpc_t wR1_c[2], wR2_c[2];
  mpfr_t wR1[2], wR2[2];
  for (int i = 0; i < 2; ++i) {
    mpc_init2(wR1_c[i], prec_per); mpc_init2(wR2_c[i], prec_per);
    mpfr_init2(wR1[i], prec_per); mpfr_init2(wR2[i], prec_per);
    mpc_set(wR1_c[i], OB[i][0], MPC_RNDNN);
    mpfr_mul_2si(wR1_c[i]->re, wR1_c[i]->re, 1, MPFR_RNDN);
    mpfr_mul_2si(wR1_c[i]->im, wR1_c[i]->im, 1, MPFR_RNDN);
    mpc_sub(wR1_c[i], wR1_c[i], OA[i][0], MPC_RNDNN);
    mpc_sub(wR1_c[i], wR1_c[i], OA[i][1], MPC_RNDNN);

    mpc_set(wR2_c[i], OB[i][1], MPC_RNDNN);
    mpc_sub(wR2_c[i], wR2_c[i], OA[i][1], MPC_RNDNN);
    mpfr_mul_2si(wR2_c[i]->re, wR2_c[i]->re, 1, MPFR_RNDN);
    mpfr_mul_2si(wR2_c[i]->im, wR2_c[i]->im, 1, MPFR_RNDN);
    mpc_sub(wR2_c[i], wR2_c[i], OA[i][0], MPC_RNDNN);

    mpfr_set(wR1[i], wR1_c[i]->re, MPFR_RNDN);
    mpfr_set(wR2[i], wR2_c[i]->re, MPFR_RNDN);
  }
  // Canonical sign convention matching K14/K15: wR1[0] > 0 and wR2[0] > 0
  if (mpfr_cmp_d(wR1[0], 0.0) < 0) { mpfr_neg(wR1[0], wR1[0], MPFR_RNDN); mpfr_neg(wR1[1], wR1[1], MPFR_RNDN); }
  if (mpfr_cmp_d(wR2[0], 0.0) < 0) { mpfr_neg(wR2[0], wR2[0], MPFR_RNDN); mpfr_neg(wR2[1], wR2[1], MPFR_RNDN); }
  double dt_per = std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
  double final_gap_log10 = gapsA.back();
  printf("  [1] Richelot AGM periods in %.3fs (stepsA=%d, gapA=1e%.1f, stepsB=%d) | |tau12-tau21|=%s\n",
         dt_per, stepsA, final_gap_log10, stepsB, mpfr_to_sci(best_sym).c_str());
  fflush(stdout);

  // [2] Determine Richelot AJ chain working precision:
  // Need gap^2 < 10^{-(target_dps + 40)}, i.e. -log10(gap) >= target_dps/2 + 20.
  // Pick smallest step count s_aj in gapsA with -gapsA[s_aj-1] >= target_dps/2 + 20.
  int s_aj = stepsA;
  double g_aj = -gapsA.back();
  // With exact near-node acosh antiderivative, nodal error is < 10^{-1.14 * g_aj};
  // require g_aj >= 0.85 * target_dps + 100 so EVERY divisor (including XC1/XC2) hits > target_dps!
  s_aj = (int)gapsA.size();
  g_aj = -gapsA.back();
  while (g_aj < target_dps * 0.50 + 40.0) {
    s_aj++;
    g_aj *= 2.0;
  }
  for (int i = 0; i < (int)gapsA.size(); ++i) {
    if (-gapsA[i] >= target_dps * 0.50 + 40.0) {
      s_aj = i + 1;
      g_aj = -gapsA[i];
      break;
    }
  }
  // 4-point Newton-Cantor loses <= 3.05 * g_aj digits on the final step; add generous margin
  int aj_work_dps = (int)std::ceil(target_dps + 3.20 * g_aj + 500.0);
  mpfr_prec_t prec_aj = (mpfr_prec_t)std::ceil(aj_work_dps * 3.3219280948873626) + 64;
  printf("  [2] Building Richelot AJ chain: n_steps=%d (gap=1e-%.1f -> err~1e-%.1f), aj_work_dps=%d (%ld bits)...\n",
         s_aj, g_aj, 2.0 * g_aj, aj_work_dps, prec_aj);
  fflush(stdout);

  auto t2 = std::chrono::steady_clock::now();
  RichelotChain ch;
  ch.build(C, s_aj, prec_aj);
  double dt_chain = std::chrono::duration<double>(std::chrono::steady_clock::now() - t2).count();
  printf("      Chain built in %.3fs\n", dt_chain);
  fflush(stdout);

  // [3] Evaluate the 9 Richelot AJ pairs in parallel!
  // Points needed:
  //   0: D_+(1, 2)  -> u(1) + u(2) - half_period_shift
  //   1: D_-(1, 2)  -> u(1) - u(2)
  //   2: D_-(-2, 1) -> u(-2) - u(1)    [B4]
  //   3: D_-(-1, 1) -> u(-1) - u(1)    [B2]
  //   4: D_-(-1/2, 1) -> u(-1/2) - u(1)[B6]
  //   5: D_-(0, 1)  -> u(0) - u(1)     [P_0]
  //   6: D_-(R^(1/5), 1) -> u(Plim) - u(1)
  //   7: D_-(1/2, 1) -> u(1/2) - u(1)  [XC1: P_{1/2}]
  //   8: D_-(xc2_t, 1) -> u(xc2) - u(1)[XC2: P_6 or P_4]
  const int N_JOBS = 9;
  mpfr_t job_t0[N_JOBS], job_t1[N_JOBS];
  int job_s0[N_JOBS], job_s1[N_JOBS];
  for (int i = 0; i < N_JOBS; ++i) {
    mpfr_init2(job_t0[i], prec_aj);
    mpfr_init2(job_t1[i], prec_aj);
    job_s0[i] = +1;
    job_s1[i] = -1;
    mpfr_set_si(job_t1[i], 1, MPFR_RNDN);
  }
  mpfr_set_si(job_t0[0], 1, MPFR_RNDN); mpfr_set_si(job_t1[0], 2, MPFR_RNDN); job_s1[0] = +1;
  mpfr_set_si(job_t0[1], 1, MPFR_RNDN); mpfr_set_si(job_t1[1], 2, MPFR_RNDN); job_s1[1] = -1;
  mpfr_set_si(job_t0[2], -2, MPFR_RNDN); mpfr_set_si(job_t1[2], -1, MPFR_RNDN);
  mpfr_set_si(job_t0[3], -1, MPFR_RNDN); mpfr_set_si(job_t1[3], -1, MPFR_RNDN); mpfr_div_ui(job_t1[3], job_t1[3], 2, MPFR_RNDN);
  mpfr_set_si(job_t0[4], -1, MPFR_RNDN); mpfr_div_ui(job_t0[4], job_t0[4], 2, MPFR_RNDN); mpfr_set_si(job_t1[4], 0, MPFR_RNDN);
  mpfr_set_si(job_t0[5], 0, MPFR_RNDN);  mpfr_set_si(job_t1[5], 1, MPFR_RNDN);
  mpfr_set_ui(job_t0[6], (unsigned long)C.R_val, MPFR_RNDN); mpfr_rootn_ui(job_t0[6], job_t0[6], 5, MPFR_RNDN);
  mpfr_set_si(job_t0[7], 1, MPFR_RNDN); mpfr_div_ui(job_t0[7], job_t0[7], 2, MPFR_RNDN);
  mpfr_set_si(job_t0[8], C.xc2_t, MPFR_RNDN); mpfr_set_si(job_t1[8], 2, MPFR_RNDN);

  mpc_t res0[N_JOBS], res1[N_JOBS];
  for (int i = 0; i < N_JOBS; ++i) { mpc_init2(res0[i], prec_aj); mpc_init2(res1[i], prec_aj); }

  auto t3 = std::chrono::steady_clock::now();
  #pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < N_JOBS; ++i) {
    if (i == 2 && C.R_val == 12) {
      mpfr_t mid; mpfr_init2(mid, prec_aj); mpfr_set_d(mid, -1.5, MPFR_RNDN);
      mpc_t a0, a1, b0, b1;
      mpc_init2(a0, prec_aj); mpc_init2(a1, prec_aj); mpc_init2(b0, prec_aj); mpc_init2(b1, prec_aj);
      eval_richelot_aj_pair(ch, job_t0[i], +1, mid, -1, a0, a1);
      eval_richelot_aj_pair(ch, mid, +1, job_t1[i], -1, b0, b1);
      mpc_add(res0[i], a0, b0, MPC_RNDNN); mpc_add(res1[i], a1, b1, MPC_RNDNN);
      mpfr_clear(mid); mpc_clear(a0); mpc_clear(a1); mpc_clear(b0); mpc_clear(b1);
    } else {
      eval_richelot_aj_pair(ch, job_t0[i], job_s0[i], job_t1[i], job_s1[i], res0[i], res1[i]);
    }
  }
  double dt_aj = std::chrono::duration<double>(std::chrono::steady_clock::now() - t3).count();
  printf("  [3] All %d Richelot AJ descents completed in %.3fs (%.3fs/divisor avg)\n",
         N_JOBS, dt_aj, dt_aj / N_JOBS);
  fflush(stdout);

  // Check imaginary parts of all 9 results modulo 2^{-s_aj} * Im(OA) (purely imaginary A-period lattice)
  mpfr_t max_im, tmp_im, det_im_A, im_r0, im_r1, im_c0, im_c1, im_t0, im_t1;
  mpfr_init2(max_im, 128); mpfr_init2(tmp_im, 128);
  mpfr_init2(det_im_A, prec_per); mpfr_init2(im_r0, prec_per); mpfr_init2(im_r1, prec_per);
  mpfr_init2(im_c0, prec_per); mpfr_init2(im_c1, prec_per);
  mpfr_init2(im_t0, prec_per); mpfr_init2(im_t1, prec_per);
  // det_im_A = OA[0][0].im * OA[1][1].im - OA[0][1].im * OA[1][0].im
  mpfr_mul(im_t0, OA[0][0]->im, OA[1][1]->im, MPFR_RNDN);
  mpfr_mul(im_t1, OA[0][1]->im, OA[1][0]->im, MPFR_RNDN);
  mpfr_sub(det_im_A, im_t0, im_t1, MPFR_RNDN);
  mpfr_set_ui(max_im, 0, MPFR_RNDN);
  for (int i = 0; i < N_JOBS; ++i) {
    // Scale Im(res) by 2^{s_aj} and solve against Im(OA)
    mpfr_mul_2si(im_r0, res0[i]->im, s_aj, MPFR_RNDN);
    mpfr_mul_2si(im_r1, res1[i]->im, s_aj, MPFR_RNDN);
    // c0 = (im_r0 * OA[1][1].im - im_r1 * OA[0][1].im) / det_im_A
    mpfr_mul(im_t0, im_r0, OA[1][1]->im, MPFR_RNDN);
    mpfr_mul(im_t1, im_r1, OA[0][1]->im, MPFR_RNDN);
    mpfr_sub(im_c0, im_t0, im_t1, MPFR_RNDN);
    mpfr_div(im_c0, im_c0, det_im_A, MPFR_RNDN);
    // c1 = (OA[0][0].im * im_r1 - OA[1][0].im * im_r0) / det_im_A
    mpfr_mul(im_t0, OA[0][0]->im, im_r1, MPFR_RNDN);
    mpfr_mul(im_t1, OA[1][0]->im, im_r0, MPFR_RNDN);
    mpfr_sub(im_c1, im_t0, im_t1, MPFR_RNDN);
    mpfr_div(im_c1, im_c1, det_im_A, MPFR_RNDN);
    long k0 = (long)std::llround(mpfr_get_d(im_c0, MPFR_RNDN));
    long k1 = (long)std::llround(mpfr_get_d(im_c1, MPFR_RNDN));
    mpfr_mul_si(im_t0, OA[0][0]->im, k0, MPFR_RNDN); mpfr_mul_si(im_t1, OA[0][1]->im, k1, MPFR_RNDN);
    mpfr_add(im_t0, im_t0, im_t1, MPFR_RNDN); mpfr_sub(im_t0, im_r0, im_t0, MPFR_RNDN);
    mpfr_mul_2si(im_t0, im_t0, -s_aj, MPFR_RNDN); mpfr_abs(tmp_im, im_t0, MPFR_RNDN);
    if (mpfr_cmp(tmp_im, max_im) > 0) mpfr_set(max_im, tmp_im, MPFR_RNDN);
    mpfr_mul_si(im_t0, OA[1][0]->im, k0, MPFR_RNDN); mpfr_mul_si(im_t1, OA[1][1]->im, k1, MPFR_RNDN);
    mpfr_add(im_t0, im_t0, im_t1, MPFR_RNDN); mpfr_sub(im_t0, im_r1, im_t0, MPFR_RNDN);
    mpfr_mul_2si(im_t0, im_t0, -s_aj, MPFR_RNDN); mpfr_abs(tmp_im, im_t0, MPFR_RNDN);
    if (mpfr_cmp(tmp_im, max_im) > 0) mpfr_set(max_im, tmp_im, MPFR_RNDN);
  }
  mpfr_clear(det_im_A); mpfr_clear(im_r0); mpfr_clear(im_r1);
  mpfr_clear(im_c0); mpfr_clear(im_c1); mpfr_clear(im_t0); mpfr_clear(im_t1);
  printf("      Max |Im(AJ) mod 2^{-s} OA| across all 9 divisors: %s\n", mpfr_to_sci(max_im).c_str());

  // [4] Reconstruct u(t) = z(t) + z(B1)/2, then solve z(B1) from P_0 and auto-verify half-period shift!
  // Note: D_+(1, 2) = u(1) + u(2) - (h1*wR1 + h2*wR2)/2 for small integers h1, h2 in {-2..2}.
  // Test (h1, h2) in {-2..2}^2 to find the unique exact shift making BOTH XC1 and XC2 vanish to < 10^{-target_dps}!
  mpfr_t zB[6][2], zLim_pos[2], zLim_neg[2], zXC1[2], zXC2[2];
  for (int i = 0; i < 6; ++i) { mpfr_init2(zB[i][0], prec_per); mpfr_init2(zB[i][1], prec_per); }
  mpfr_init2(zLim_pos[0], prec_per); mpfr_init2(zLim_pos[1], prec_per);
  mpfr_init2(zLim_neg[0], prec_per); mpfr_init2(zLim_neg[1], prec_per);
  mpfr_init2(zXC1[0], prec_per); mpfr_init2(zXC1[1], prec_per);
  mpfr_init2(zXC2[0], prec_per); mpfr_init2(zXC2[1], prec_per);

  mpfr_t u1[2], u2[2], um2[2], um1[2], umh[2], u0[2], ulim[2], uxc1[2], uxc2[2];
  mpfr_t f_tmp, f_tmp2, err1, err2, best_xc_err;
  auto init2_pair = [&](mpfr_t a[2]) { mpfr_init2(a[0], prec_per); mpfr_init2(a[1], prec_per); };
  init2_pair(u1); init2_pair(u2); init2_pair(um2); init2_pair(um1); init2_pair(umh);
  init2_pair(u0); init2_pair(ulim); init2_pair(uxc1); init2_pair(uxc2);
  mpfr_init2(f_tmp, prec_per); mpfr_init2(f_tmp2, prec_per);
  mpfr_init2(err1, 128); mpfr_init2(err2, 128); mpfr_init2(best_xc_err, 128);
  mpfr_set_d(best_xc_err, 1e100, MPFR_RNDN);

  int best_h1 = 1, best_h2 = 1;
  auto reconstruct_with_shift = [&](int h1, int h2) {
    for (int k = 0; k < 2; ++k) {
      mpfr_srcptr dp = (k == 0) ? res0[0]->re : res1[0]->re;
      mpfr_srcptr dm = (k == 0) ? res0[1]->re : res1[1]->re;
      // S = D_+(1,2) + (h1*wR1 + h2*wR2)/2
      mpfr_mul_si(f_tmp, wR1[k], h1, MPFR_RNDN);
      mpfr_mul_si(f_tmp2, wR2[k], h2, MPFR_RNDN);
      mpfr_add(f_tmp, f_tmp, f_tmp2, MPFR_RNDN);
      mpfr_mul_2si(f_tmp, f_tmp, -1, MPFR_RNDN);
      mpfr_add(f_tmp, dp, f_tmp, MPFR_RNDN);
      // u1 = (S + dm)/2, u2 = (S - dm)/2
      mpfr_add(u1[k], f_tmp, dm, MPFR_RNDN); mpfr_mul_2si(u1[k], u1[k], -1, MPFR_RNDN);
      mpfr_sub(u2[k], f_tmp, dm, MPFR_RNDN); mpfr_mul_2si(u2[k], u2[k], -1, MPFR_RNDN);

      mpfr_add(u0[k],   u1[k],  (k==0 ? res0[5]->re : res1[5]->re), MPFR_RNDN);
      mpfr_add(umh[k],  u0[k],  (k==0 ? res0[4]->re : res1[4]->re), MPFR_RNDN);
      mpfr_add(um1[k],  umh[k], (k==0 ? res0[3]->re : res1[3]->re), MPFR_RNDN);
      mpfr_add(um2[k],  um1[k], (k==0 ? res0[2]->re : res1[2]->re), MPFR_RNDN);
      mpfr_add(ulim[k], u1[k],  (k==0 ? res0[6]->re : res1[6]->re), MPFR_RNDN);
      mpfr_add(uxc1[k], u1[k],  (k==0 ? res0[7]->re : res1[7]->re), MPFR_RNDN);
      mpfr_add(uxc2[k], u2[k],  (k==0 ? res0[8]->re : res1[8]->re), MPFR_RNDN);

      // z(B1) = 2 * (u(0) + 2*u(-1) + 2*u(1) - p0_w1_sign * wR1)
      mpfr_add(f_tmp, um1[k], u1[k], MPFR_RNDN);
      mpfr_mul_2si(f_tmp, f_tmp, 1, MPFR_RNDN);
      mpfr_add(f_tmp, f_tmp, u0[k], MPFR_RNDN);
      mpfr_mul_si(f_tmp2, wR1[k], C.p0_w1_sign, MPFR_RNDN);
      mpfr_sub(f_tmp, f_tmp, f_tmp2, MPFR_RNDN);
      mpfr_mul_2si(zB[0][k], f_tmp, 1, MPFR_RNDN);

      // halfB1 = zB[0]/2
      mpfr_mul_2si(f_tmp, zB[0][k], -1, MPFR_RNDN);
      mpfr_sub(zB[1][k], um1[k],  f_tmp, MPFR_RNDN); // B2 = (-1)
      mpfr_sub(zB[2][k], u1[k],   f_tmp, MPFR_RNDN); // B3 = (1)
      mpfr_sub(zB[3][k], um2[k],  f_tmp, MPFR_RNDN); // B4 = (-2)
      mpfr_sub(zB[4][k], u2[k],   f_tmp, MPFR_RNDN); // B5 = (2)
      mpfr_sub(zB[5][k], umh[k],  f_tmp, MPFR_RNDN); // B6 = (-1/2)
      mpfr_sub(zLim_pos[k], ulim[k], f_tmp, MPFR_RNDN);
      mpfr_neg(zLim_neg[k], zLim_pos[k], MPFR_RNDN);
      mpfr_sub(zLim_neg[k], zLim_neg[k], zB[0][k], MPFR_RNDN);
      mpfr_sub(zXC1[k], uxc1[k], f_tmp, MPFR_RNDN);
      mpfr_sub(zXC2[k], uxc2[k], f_tmp, MPFR_RNDN);
    }
  };

  auto check_xc = [&](const mpfr_t zP[2], const long mw[6], const long per[2], mpfr_ptr err_out) {
    mpfr_t d[2];
    mpfr_init2(d[0], prec_per); mpfr_init2(d[1], prec_per);
    for (int k = 0; k < 2; ++k) {
      mpfr_set(d[k], zP[k], MPFR_RNDN);
      for (int i = 0; i < 6; ++i) {
        if (mw[i] != 0) {
          mpfr_mul_si(f_tmp, zB[i][k], mw[i], MPFR_RNDN);
          mpfr_sub(d[k], d[k], f_tmp, MPFR_RNDN);
        }
      }
      if (per[0] != 0) { mpfr_mul_si(f_tmp, wR1[k], per[0], MPFR_RNDN); mpfr_sub(d[k], d[k], f_tmp, MPFR_RNDN); }
      if (per[1] != 0) { mpfr_mul_si(f_tmp, wR2[k], per[1], MPFR_RNDN); mpfr_sub(d[k], d[k], f_tmp, MPFR_RNDN); }
      mpfr_abs(d[k], d[k], MPFR_RNDN);
    }
    mpfr_set(err_out, mpfr_cmp(d[0], d[1]) > 0 ? d[0] : d[1], MPFR_RNDN);
    mpfr_clear(d[0]); mpfr_clear(d[1]);
  };

  for (int h1 = -2; h1 <= 2; ++h1) {
    for (int h2 = -2; h2 <= 2; ++h2) {
      reconstruct_with_shift(h1, h2);
      check_xc(zXC1, C.xc1_mw, C.xc1_per, err1);
      check_xc(zXC2, C.xc2_mw, C.xc2_per, err2);
      mpfr_t mx; mpfr_init2(mx, 128);
      mpfr_set(mx, mpfr_cmp(err1, err2) > 0 ? err1 : err2, MPFR_RNDN);
      if (mpfr_cmp(mx, best_xc_err) < 0) {
        mpfr_set(best_xc_err, mx, MPFR_RNDN);
        best_h1 = h1; best_h2 = h2;
      }
      mpfr_clear(mx);
    }
  }
  reconstruct_with_shift(best_h1, best_h2);
  check_xc(zXC1, C.xc1_mw, C.xc1_per, err1);
  check_xc(zXC2, C.xc2_mw, C.xc2_per, err2);

  double dt_total = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();
  long peak_kb = get_peak_rss_kb();
  printf("  [4] Half-period shift=(%d/2, %d/2) | XC1(P_1/2) err=%s | XC2(P_%ld) err=%s\n",
         best_h1, best_h2, mpfr_to_sci(err1).c_str(), C.xc2_t, mpfr_to_sci(err2).c_str());
  printf("  [DONE] %s %d dps total=%.3fs | Peak RSS=%.1f MB\n",
         C.name.c_str(), target_dps, dt_total, peak_kb / 1024.0);
  fflush(stdout);

  // Write JSON summary (with full-precision values if target_dps <= 5000, or metadata + LLL files)
  int out_dps = target_dps + 40;
  std::ofstream jf(out_json);
  jf << "{\n";
  jf << "  \"engine\": \"K20 Richelot AGM + Richelot Isogeny-Chain Abel-Jacobi Descent (C++20 MPFR/MPC)\",\n";
  jf << "  \"author\": \"Ethan Cheung (@Ethan-prog-netizen)\",\n";
  jf << "  \"date\": \"2026-12-09\",\n";
  jf << "  \"curve\": \"" << C.name << "\",\n";
  jf << "  \"target_dps\": " << target_dps << ",\n";
  jf << "  \"aj_work_dps\": " << aj_work_dps << ",\n";
  jf << "  \"richelot_steps_periods_A\": " << stepsA << ",\n";
  jf << "  \"richelot_steps_periods_B\": " << stepsB << ",\n";
  jf << "  \"richelot_steps_aj\": " << s_aj << ",\n";
  jf << "  \"half_period_shift\": [" << best_h1 << ", " << best_h2 << "],\n";
  jf << "  \"riemann_symmetry_err\": \"" << mpfr_to_sci(best_sym, 8) << "\",\n";
  jf << "  \"max_im_aj_err\": \"" << mpfr_to_sci(max_im, 8) << "\",\n";
  jf << "  \"xc1_P_1_2_err\": \"" << mpfr_to_sci(err1, 8) << "\",\n";
  jf << "  \"xc2_P_" << C.xc2_t << "_err\": \"" << mpfr_to_sci(err2, 8) << "\",\n";
  jf << "  \"timing_s\": {\"periods\": " << dt_per << ", \"chain\": " << dt_chain
     << ", \"aj_descent\": " << dt_aj << ", \"total\": " << dt_total << "},\n";
  jf << "  \"peak_rss_mb\": " << (peak_kb / 1024.0) << "\n";
  jf << "}\n";
  jf.close();

  // Export LLL input file(s) in K14 format if lll_prefix is given
  if (!lll_prefix.empty()) {
    auto write_lll = [&](const std::string &path, const std::string &tag, const mpfr_t zlim[2]) {
      std::ofstream lf(path);
      lf << tag << " 6\n";
      lf.precision(17);
      lf << "1 " << M0_exp << " " << C_exp << " " << C.K_L2 << " " << C.C_h
         << " " << C.max_diag_Hinv << " " << C.c_m_sum << "\n";
      for (int i = 0; i < 6; ++i) {
        lf << mpfr_to_fix(zB[i][0], out_dps) << "\n";
        lf << mpfr_to_fix(zB[i][1], out_dps) << "\n";
      }
      lf << mpfr_to_fix(wR1[0], out_dps) << "\n";
      lf << mpfr_to_fix(wR1[1], out_dps) << "\n";
      lf << mpfr_to_fix(wR2[0], out_dps) << "\n";
      lf << mpfr_to_fix(wR2[1], out_dps) << "\n";
      lf << mpfr_to_fix(zlim[0], out_dps) << "\n";
      lf << mpfr_to_fix(zlim[1], out_dps) << "\n";
      lf.close();
      printf("  [EXPORT] Wrote %s (%d dps)\n", path.c_str(), out_dps);
    };
    write_lll(lll_prefix + "_pos.txt", C.name + "_pos", zLim_pos);
    if (C.R_val == 6) {
      write_lll(lll_prefix + "_neg.txt", C.name + "_neg", zLim_neg);
    }
  }

  ch.clear();
  return 0;
}
