// Wave v151 Wall-1 Kill Agent W4:
// Pure-Real Bost-Mestre Richelot AGM 100,000-Digit Period Matrix Engine
// Benchmarks H_{3/2}, H_4, H_6, H_{12} live at 60,000d and 100,000d,
// verifying Riemann bilinear symmetry |tau_01 - tau_10| < 10^{-dps}.
//
// Author: Ethan Cheung (@Ethan-prog-netizen)
// Date: 2026-12-09

#include "gmp_mpfr_abi.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <omp.h>
#include <string>
#include <vector>

struct CurveSpec {
  std::string name;
  int64_t coeffs[7]; // ascending degree 0..6
  int n_real_roots;  // 0 for H_{3/2}, 2 for H_4, H_6, H_12
  double real_seeds[2];
  double cplx_seeds[3][2]; // positive-imag seeds
};

static const CurveSpec CURVES[4] = {
  {"H_3_2", {81, 96, 0, -300, 0, 96, 36}, 0, {0.0, 0.0},
   {{-2.0124266900, 1.2729924935}, {-0.3968468897, 0.4286592220}, {1.0759402464, 0.0719852605}}},
  {"H_4",   {144, 64, 0, -200, 0, 64, 9}, 2, {-6.6040492811, -2.1135739576},
   {{-0.4576693007, 0.6912280113}, {1.2609253645, 0.2792455428}, {0.0, 0.0}}},
  {"H_6",   {324, 96, 0, -300, 0, 96, 9}, 2, {-10.3565127142, -2.0143887076},
   {{-0.4863994945, 0.8103506440}, {1.3385168720, 0.3744510140}, {0.0, 0.0}}},
  {"H_12",  {1296, 192, 0, -600, 0, 192, 9}, 2, {-21.1848606795, -2.0210866879},
   {{-0.5409655920, 1.0313521225}, {1.4772726090, 0.5452449746}, {0.0, 0.0}}}
};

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
  char *buf = nullptr;
  mpfr_asprintf(&buf, "%.*Re", digits, x);
  std::string s(buf);
  mpfr_free_str(buf);
  return s;
}

static void refine_real_root(const int64_t C[7], mpfr_ptr out, double seed, mpfr_prec_t prec) {
  mpfr_prec_t p = 128;
  mpfr_t r; mpfr_init2(r, p); mpfr_set_d(r, seed, MPFR_RNDN);
  while (true) {
    mpfr_prec_t pn = std::min(prec, p * 2);
    mpfr_t rn, fv, dfv, step;
    mpfr_init2(rn, pn); mpfr_init2(fv, pn); mpfr_init2(dfv, pn); mpfr_init2(step, pn);
    mpfr_set(rn, r, MPFR_RNDN);
    for (int it = 0; it < 4; ++it) {
      mpfr_set_si(fv, C[6], MPFR_RNDN);
      mpfr_set_si(dfv, 6 * C[6], MPFR_RNDN);
      for (int k = 5; k >= 0; --k) {
        mpfr_mul(fv, fv, rn, MPFR_RNDN);
        mpfr_add_si(fv, fv, C[k], MPFR_RNDN);
        if (k >= 1) {
          mpfr_mul(dfv, dfv, rn, MPFR_RNDN);
          mpfr_add_si(dfv, dfv, (long)(k * C[k]), MPFR_RNDN);
        }
      }
      mpfr_div(step, fv, dfv, MPFR_RNDN);
      mpfr_sub(rn, rn, step, MPFR_RNDN);
    }
    mpfr_clear(r); mpfr_init2(r, pn); mpfr_set(r, rn, MPFR_RNDN);
    mpfr_clear(rn); mpfr_clear(fv); mpfr_clear(dfv); mpfr_clear(step);
    if (pn >= prec) break;
    p = pn;
  }
  mpfr_set(out, r, MPFR_RNDN);
  mpfr_clear(r);
}

static void refine_complex_root(const int64_t C[7], mpc_ptr out, double sr, double si, mpfr_prec_t prec) {
  mpfr_prec_t p = 128;
  mpc_t r; mpc_init2(r, p); mpc_set_d_d(r, sr, si, MPC_RNDNN);
  while (true) {
    mpfr_prec_t pn = std::min(prec, p * 2);
    mpc_t rn, fv, dfv, step;
    mpc_init2(rn, pn); mpc_init2(fv, pn); mpc_init2(dfv, pn); mpc_init2(step, pn);
    mpc_set(rn, r, MPC_RNDNN);
    for (int it = 0; it < 4; ++it) {
      mpc_set_si(fv, C[6], MPC_RNDNN);
      mpc_set_si(dfv, 6 * C[6], MPC_RNDNN);
      for (int k = 5; k >= 0; --k) {
        mpc_mul(fv, fv, rn, MPC_RNDNN);
        mpfr_add_si(fv->re, fv->re, C[k], MPFR_RNDN);
        if (k >= 1) {
          mpc_mul(dfv, dfv, rn, MPC_RNDNN);
          mpfr_add_si(dfv->re, dfv->re, (long)(k * C[k]), MPFR_RNDN);
        }
      }
      mpc_div(step, fv, dfv, MPC_RNDNN);
      mpc_sub(rn, rn, step, MPC_RNDNN);
    }
    mpc_clear(r); mpc_init2(r, pn); mpc_set(r, rn, MPC_RNDNN);
    mpc_clear(rn); mpc_clear(fv); mpc_clear(dfv); mpc_clear(step);
    if (pn >= prec) break;
    p = pn;
  }
  mpc_set(out, r, MPC_RNDNN);
  mpc_clear(r);
}

struct Quad {
  mpfr_t a, b, c;
  explicit Quad(mpfr_prec_t p) { mpfr_init2(a, p); mpfr_init2(b, p); mpfr_init2(c, p); }
  ~Quad() { mpfr_clear(a); mpfr_clear(b); mpfr_clear(c); }
};

static void make_quad_real(Quad &Q, mpfr_srcptr u, mpfr_srcptr v) {
  mpfr_set_ui(Q.a, 1, MPFR_RNDN);
  mpfr_add(Q.b, u, v, MPFR_RNDN); mpfr_neg(Q.b, Q.b, MPFR_RNDN);
  mpfr_mul(Q.c, u, v, MPFR_RNDN);
}

static void make_quad_conj(Quad &Q, mpc_srcptr z, mpfr_prec_t prec) {
  mpfr_t t1, t2; mpfr_init2(t1, prec); mpfr_init2(t2, prec);
  mpfr_set_ui(Q.a, 1, MPFR_RNDN);
  mpfr_mul_2si(Q.b, z->re, 1, MPFR_RNDN); mpfr_neg(Q.b, Q.b, MPFR_RNDN);
  mpfr_sqr(t1, z->re, MPFR_RNDN); mpfr_sqr(t2, z->im, MPFR_RNDN); mpfr_add(Q.c, t1, t2, MPFR_RNDN);
  mpfr_clear(t1); mpfr_clear(t2);
}

static void quad_bracket(Quad &H, const Quad &A, const Quad &B, mpfr_prec_t prec) {
  mpfr_t t1, t2; mpfr_init2(t1, prec); mpfr_init2(t2, prec);
  mpfr_mul(t1, A.a, B.b, MPFR_RNDN); mpfr_mul(t2, A.b, B.a, MPFR_RNDN);
  mpfr_sub(H.a, t1, t2, MPFR_RNDN);
  mpfr_mul(t1, A.a, B.c, MPFR_RNDN); mpfr_mul(t2, B.a, A.c, MPFR_RNDN);
  mpfr_sub(H.b, t1, t2, MPFR_RNDN); mpfr_mul_2si(H.b, H.b, 1, MPFR_RNDN);
  mpfr_mul(t1, A.b, B.c, MPFR_RNDN); mpfr_mul(t2, A.c, B.b, MPFR_RNDN);
  mpfr_sub(H.c, t1, t2, MPFR_RNDN);
  mpfr_clear(t1); mpfr_clear(t2);
}

static void quad_det3(mpfr_ptr D, const Quad &P0, const Quad &P1, const Quad &P2, mpfr_prec_t prec) {
  mpfr_t t1, t2, t3, m0, m1, m2;
  mpfr_init2(t1, prec); mpfr_init2(t2, prec); mpfr_init2(t3, prec);
  mpfr_init2(m0, prec); mpfr_init2(m1, prec); mpfr_init2(m2, prec);
  mpfr_mul(t1, P1.b, P2.c, MPFR_RNDN); mpfr_mul(t2, P1.c, P2.b, MPFR_RNDN); mpfr_sub(m0, t1, t2, MPFR_RNDN);
  mpfr_mul(t1, P1.a, P2.c, MPFR_RNDN); mpfr_mul(t2, P1.c, P2.a, MPFR_RNDN); mpfr_sub(m1, t1, t2, MPFR_RNDN);
  mpfr_mul(t1, P1.a, P2.b, MPFR_RNDN); mpfr_mul(t2, P1.b, P2.a, MPFR_RNDN); mpfr_sub(m2, t1, t2, MPFR_RNDN);
  mpfr_mul(t1, P0.a, m0, MPFR_RNDN);
  mpfr_mul(t2, P0.b, m1, MPFR_RNDN);
  mpfr_mul(t3, P0.c, m2, MPFR_RNDN);
  mpfr_sub(D, t1, t2, MPFR_RNDN); mpfr_add(D, D, t3, MPFR_RNDN);
  mpfr_clear(t1); mpfr_clear(t2); mpfr_clear(t3);
  mpfr_clear(m0); mpfr_clear(m1); mpfr_clear(m2);
}

static void quad_roots_real(const Quad &Q, mpfr_ptr u, mpfr_ptr v, mpfr_prec_t prec) {
  mpfr_t disc, t1, denom;
  mpfr_init2(disc, prec); mpfr_init2(t1, prec); mpfr_init2(denom, prec);
  mpfr_sqr(disc, Q.b, MPFR_RNDN);
  mpfr_mul(t1, Q.a, Q.c, MPFR_RNDN); mpfr_mul_2si(t1, t1, 2, MPFR_RNDN);
  mpfr_sub(disc, disc, t1, MPFR_RNDN);
  mpfr_sqrt(disc, disc, MPFR_RNDN);
  mpfr_mul_2si(denom, Q.a, 1, MPFR_RNDN);
  mpfr_neg(t1, Q.b, MPFR_RNDN);
  mpfr_sub(u, t1, disc, MPFR_RNDN); mpfr_div(u, u, denom, MPFR_RNDN);
  mpfr_add(v, t1, disc, MPFR_RNDN); mpfr_div(v, v, denom, MPFR_RNDN);
  if (mpfr_cmp(u, v) > 0) mpfr_swap(u, v);
  mpfr_clear(disc); mpfr_clear(t1); mpfr_clear(denom);
}

static inline bool in_rp1_iv(mpfr_srcptr x, mpfr_srcptr u, mpfr_srcptr v) {
  if (mpfr_cmp(u, v) < 0) return mpfr_cmp(u, x) < 0 && mpfr_cmp(x, v) < 0;
  return mpfr_cmp(x, u) > 0 || mpfr_cmp(x, v) < 0;
}

struct BenchOut {
  std::string curve;
  int target_dps;
  long prec_bits;
  double t_roots_s;
  double t_agmA_s;
  double t_agmB_s;
  double t_total_s;
  int stepsA;
  int stepsB;
  std::string riemann_err;
  double riemann_digits;
  double det_im_tau;
  double peak_rss_mb;
};

static BenchOut benchmark_curve(const CurveSpec &C, int target_dps) {
  auto t0 = std::chrono::steady_clock::now();
  int work_dps = target_dps + 200;
  mpfr_prec_t prec = (mpfr_prec_t)std::ceil(work_dps * 3.3219280948873626) + 128;

  Quad P0(prec), P1(prec), P2(prec);
  if (C.n_real_roots == 0) {
    mpc_t z0, z1, z2;
    mpc_init2(z0, prec); mpc_init2(z1, prec); mpc_init2(z2, prec);
    #pragma omp parallel sections
    {
      #pragma omp section
      refine_complex_root(C.coeffs, z0, C.cplx_seeds[0][0], C.cplx_seeds[0][1], prec);
      #pragma omp section
      {
        refine_complex_root(C.coeffs, z1, C.cplx_seeds[1][0], C.cplx_seeds[1][1], prec);
        refine_complex_root(C.coeffs, z2, C.cplx_seeds[2][0], C.cplx_seeds[2][1], prec);
      }
    }
    make_quad_conj(P0, z0, prec);
    make_quad_conj(P1, z1, prec);
    make_quad_conj(P2, z2, prec);
    mpc_clear(z0); mpc_clear(z1); mpc_clear(z2);
  } else {
    mpfr_t r0, r1; mpfr_init2(r0, prec); mpfr_init2(r1, prec);
    mpc_t z0, z1; mpc_init2(z0, prec); mpc_init2(z1, prec);
    #pragma omp parallel sections
    {
      #pragma omp section
      {
        refine_real_root(C.coeffs, r0, C.real_seeds[0], prec);
        refine_real_root(C.coeffs, r1, C.real_seeds[1], prec);
      }
      #pragma omp section
      {
        refine_complex_root(C.coeffs, z0, C.cplx_seeds[0][0], C.cplx_seeds[0][1], prec);
        refine_complex_root(C.coeffs, z1, C.cplx_seeds[1][0], C.cplx_seeds[1][1], prec);
      }
    }
    make_quad_real(P0, r0, r1);
    make_quad_conj(P1, z0, prec);
    make_quad_conj(P2, z1, prec);
    mpfr_clear(r0); mpfr_clear(r1); mpc_clear(z0); mpc_clear(z1);
  }
  double t_roots = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

  // Step 0 Richelot -> 6 real roots rs1[0..5]
  Quad Q0(prec), Q1(prec), Q2(prec);
  quad_bracket(Q0, P1, P2, prec);
  quad_bracket(Q1, P2, P0, prec);
  quad_bracket(Q2, P0, P1, prec);
  mpfr_t D0, c1, lead, pi2;
  mpfr_init2(D0, prec); mpfr_init2(c1, prec); mpfr_init2(lead, prec); mpfr_init2(pi2, prec);
  mpfr_const_pi(pi2, MPFR_RNDN); mpfr_mul_2si(pi2, pi2, 1, MPFR_RNDN);
  quad_det3(D0, P0, P1, P2, prec);
  mpfr_mul(lead, Q0.a, Q1.a, MPFR_RNDN); mpfr_mul(lead, lead, Q2.a, MPFR_RNDN);
  mpfr_div(c1, lead, D0, MPFR_RNDN); mpfr_abs(c1, c1, MPFR_RNDN);
  mpfr_mul_ui(c1, c1, (unsigned long)C.coeffs[6], MPFR_RNDN);
  mpfr_mul_2si(c1, c1, -2, MPFR_RNDN);

  mpfr_t rs1[6];
  for (int i = 0; i < 6; ++i) mpfr_init2(rs1[i], prec);
  quad_roots_real(Q0, rs1[0], rs1[1], prec);
  quad_roots_real(Q1, rs1[2], rs1[3], prec);
  quad_roots_real(Q2, rs1[4], rs1[5], prec);
  for (int i = 0; i < 6; ++i)
    for (int j = i + 1; j < 6; ++j)
      if (mpfr_cmp(rs1[i], rs1[j]) > 0) mpfr_swap(rs1[i], rs1[j]);

  auto run_agm = [&](int shift, mpfr_t res[3][2], double &dt_out) -> int {
    auto ta0 = std::chrono::steady_clock::now();
    mpfr_t pu[3], pv[3], all6[6], c_cur, D, sC, prod, diff, max_gap, tmp;
    for (int i = 0; i < 3; ++i) { mpfr_init2(pu[i], prec); mpfr_init2(pv[i], prec); }
    for (int i = 0; i < 6; ++i) mpfr_init2(all6[i], prec);
    mpfr_init2(c_cur, prec); mpfr_init2(D, prec); mpfr_init2(sC, prec);
    mpfr_init2(prod, prec); mpfr_init2(diff, prec); mpfr_init2(max_gap, prec); mpfr_init2(tmp, prec);

    mpfr_set(c_cur, c1, MPFR_RNDN);
    if (shift == 0) {
      mpfr_set(pu[0], rs1[0], MPFR_RNDN); mpfr_set(pv[0], rs1[1], MPFR_RNDN);
      mpfr_set(pu[1], rs1[2], MPFR_RNDN); mpfr_set(pv[1], rs1[3], MPFR_RNDN);
      mpfr_set(pu[2], rs1[4], MPFR_RNDN); mpfr_set(pv[2], rs1[5], MPFR_RNDN);
    } else {
      mpfr_set(pu[0], rs1[1], MPFR_RNDN); mpfr_set(pv[0], rs1[2], MPFR_RNDN);
      mpfr_set(pu[1], rs1[3], MPFR_RNDN); mpfr_set(pv[1], rs1[4], MPFR_RNDN);
      mpfr_set(pu[2], rs1[5], MPFR_RNDN); mpfr_set(pv[2], rs1[0], MPFR_RNDN);
    }

    Quad G0(prec), G1(prec), G2(prec), H0(prec), H1(prec), H2(prec);
    int steps = 0;
    for (int it = 0; it < 30; ++it) {
      steps = it + 1;
      make_quad_real(G0, pu[0], pv[0]); make_quad_real(G1, pu[1], pv[1]); make_quad_real(G2, pu[2], pv[2]);
      quad_bracket(H0, G1, G2, prec); quad_bracket(H1, G2, G0, prec); quad_bracket(H2, G0, G1, prec);
      quad_det3(D, G0, G1, G2, prec);
      mpfr_mul(tmp, H0.a, H1.a, MPFR_RNDN); mpfr_mul(tmp, tmp, H2.a, MPFR_RNDN);
      mpfr_div(tmp, tmp, D, MPFR_RNDN); mpfr_abs(tmp, tmp, MPFR_RNDN);
      mpfr_mul_2si(tmp, tmp, -2, MPFR_RNDN);
      mpfr_mul(c_cur, c_cur, tmp, MPFR_RNDN);

      quad_roots_real(H0, all6[0], all6[1], prec);
      quad_roots_real(H1, all6[2], all6[3], prec);
      quad_roots_real(H2, all6[4], all6[5], prec);
      for (int i = 0; i < 6; ++i)
        for (int j = i + 1; j < 6; ++j)
          if (mpfr_cmp(all6[i], all6[j]) > 0) mpfr_swap(all6[i], all6[j]);

      // Pole-free RP^1 interval-nested pairing rule
      int e_in = 0, o_in = 0;
      const int ev[3][2] = {{0,1},{2,3},{4,5}};
      const int od[3][2] = {{1,2},{3,4},{5,0}};
      for (int k = 0; k < 3; ++k) {
        for (int m = 0; m < 3; ++m) {
          if (in_rp1_iv(all6[ev[k][0]], pu[m], pv[m]) && in_rp1_iv(all6[ev[k][1]], pu[m], pv[m])) { e_in++; break; }
        }
        for (int m = 0; m < 3; ++m) {
          if (in_rp1_iv(all6[od[k][0]], pu[m], pv[m]) && in_rp1_iv(all6[od[k][1]], pu[m], pv[m])) { o_in++; break; }
        }
      }
      if (e_in >= o_in) {
        for (int k = 0; k < 3; ++k) { mpfr_set(pu[k], all6[ev[k][0]], MPFR_RNDN); mpfr_set(pv[k], all6[ev[k][1]], MPFR_RNDN); }
      } else {
        for (int k = 0; k < 3; ++k) { mpfr_set(pu[k], all6[od[k][0]], MPFR_RNDN); mpfr_set(pv[k], all6[od[k][1]], MPFR_RNDN); }
      }

      mpfr_set_ui(max_gap, 0, MPFR_RNDN);
      for (int k = 0; k < 3; ++k) {
        mpfr_sub(diff, pu[k], pv[k], MPFR_RNDN); mpfr_abs(diff, diff, MPFR_RNDN);
        if (mpfr_cmp(diff, max_gap) > 0) mpfr_set(max_gap, diff, MPFR_RNDN);
      }
      if (it >= 5 && (mpfr_zero_p(max_gap) || max_gap->_mpfr_exp < -(mpfr_exp_t)(prec / 2 + 64))) {
        // One more step if not yet at full precision? Actually max_gap < 2^{-prec/2} means O(r^2) < 2^{-prec}!
        // Do 1 extra step to reach full machine precision for maximum safety
        if (max_gap->_mpfr_exp < -(mpfr_exp_t)(prec - 64) || mpfr_zero_p(max_gap)) break;
      }
    }

    mpfr_sqrt(sC, c_cur, MPFR_RNDN);
    mpfr_t al[3];
    for (int k = 0; k < 3; ++k) {
      mpfr_init2(al[k], prec);
      mpfr_add(al[k], pu[k], pv[k], MPFR_RNDN); mpfr_mul_2si(al[k], al[k], -1, MPFR_RNDN);
    }
    for (int k = 0; k < 3; ++k) {
      mpfr_set_ui(prod, 1, MPFR_RNDN);
      for (int j = 0; j < 3; ++j) {
        if (j == k) continue;
        mpfr_sub(diff, al[k], al[j], MPFR_RNDN); mpfr_mul(prod, prod, diff, MPFR_RNDN);
      }
      mpfr_mul(prod, prod, sC, MPFR_RNDN);
      mpfr_div(res[k][0], pi2, prod, MPFR_RNDN);
      mpfr_mul(res[k][1], res[k][0], al[k], MPFR_RNDN);
    }
    for (int k = 0; k < 3; ++k) mpfr_clear(al[k]);
    for (int i = 0; i < 3; ++i) { mpfr_clear(pu[i]); mpfr_clear(pv[i]); }
    for (int i = 0; i < 6; ++i) mpfr_clear(all6[i]);
    mpfr_clear(c_cur); mpfr_clear(D); mpfr_clear(sC); mpfr_clear(prod);
    mpfr_clear(diff); mpfr_clear(max_gap); mpfr_clear(tmp);
    dt_out = std::chrono::duration<double>(std::chrono::steady_clock::now() - ta0).count();
    return steps;
  };

  mpfr_t res0[3][2], res1[3][2];
  for (int k = 0; k < 3; ++k) for (int i = 0; i < 2; ++i) { mpfr_init2(res0[k][i], prec); mpfr_init2(res1[k][i], prec); }
  double tA = 0, tB = 0;
  int stepsA = 0, stepsB = 0;
  #pragma omp parallel sections
  {
    #pragma omp section
    stepsA = run_agm(0, res0, tA);
    #pragma omp section
    stepsB = run_agm(1, res1, tB);
  }

  // Canonical Riemann symmetry check: O1 = [res0[0], res0[2]], B = [res1[0], -res1[1]], M = O1^{-1} * B
  mpfr_t detO, m00, m01, m10, m11, t1, t2, rerr, detM;
  mpfr_init2(detO, prec); mpfr_init2(m00, prec); mpfr_init2(m01, prec);
  mpfr_init2(m10, prec); mpfr_init2(m11, prec); mpfr_init2(t1, prec); mpfr_init2(t2, prec);
  mpfr_init2(rerr, prec); mpfr_init2(detM, prec);

  mpfr_mul(t1, res0[0][0], res0[2][1], MPFR_RNDN);
  mpfr_mul(t2, res0[2][0], res0[0][1], MPFR_RNDN);
  mpfr_sub(detO, t1, t2, MPFR_RNDN);

  // M = (1/detO) * [[O1_11, -O1_01], [-O1_10, O1_00]] * [[res1[0][0], -res1[1][0]], [res1[0][1], -res1[1][1]]]
  mpfr_mul(t1, res0[2][1], res1[0][0], MPFR_RNDN); mpfr_mul(t2, res0[2][0], res1[0][1], MPFR_RNDN);
  mpfr_sub(m00, t1, t2, MPFR_RNDN); mpfr_div(m00, m00, detO, MPFR_RNDN);

  mpfr_mul(t1, res0[2][1], res1[1][0], MPFR_RNDN); mpfr_mul(t2, res0[2][0], res1[1][1], MPFR_RNDN);
  mpfr_sub(m01, t2, t1, MPFR_RNDN); mpfr_div(m01, m01, detO, MPFR_RNDN);

  mpfr_mul(t1, res0[0][0], res1[0][1], MPFR_RNDN); mpfr_mul(t2, res0[0][1], res1[0][0], MPFR_RNDN);
  mpfr_sub(m10, t1, t2, MPFR_RNDN); mpfr_div(m10, m10, detO, MPFR_RNDN);

  mpfr_mul(t1, res0[0][0], res1[1][1], MPFR_RNDN); mpfr_mul(t2, res0[0][1], res1[1][0], MPFR_RNDN);
  mpfr_sub(m11, t2, t1, MPFR_RNDN); mpfr_div(m11, m11, detO, MPFR_RNDN);

  mpfr_sub(rerr, m01, m10, MPFR_RNDN); mpfr_abs(rerr, rerr, MPFR_RNDN);
  mpfr_mul(t1, m00, m11, MPFR_RNDN); mpfr_mul(t2, m01, m10, MPFR_RNDN); mpfr_sub(detM, t1, t2, MPFR_RNDN);

  double rdigs = mpfr_zero_p(rerr) ? (double)work_dps : -(double)rerr->_mpfr_exp * std::log10(2.0);
  double dt_tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

  BenchOut bo;
  bo.curve = C.name;
  bo.target_dps = target_dps;
  bo.prec_bits = (long)prec;
  bo.t_roots_s = t_roots;
  bo.t_agmA_s = tA;
  bo.t_agmB_s = tB;
  bo.t_total_s = dt_tot;
  bo.stepsA = stepsA;
  bo.stepsB = stepsB;
  bo.riemann_err = mpfr_to_sci(rerr, 8);
  bo.riemann_digits = rdigs;
  bo.det_im_tau = mpfr_get_d(detM, MPFR_RNDN);
  bo.peak_rss_mb = get_peak_rss_kb() / 1024.0;

  mpfr_clear(detO); mpfr_clear(m00); mpfr_clear(m01); mpfr_clear(m10); mpfr_clear(m11);
  mpfr_clear(t1); mpfr_clear(t2); mpfr_clear(rerr); mpfr_clear(detM);
  for (int k = 0; k < 3; ++k) for (int i = 0; i < 2; ++i) { mpfr_clear(res0[k][i]); mpfr_clear(res1[k][i]); }
  for (int i = 0; i < 6; ++i) mpfr_clear(rs1[i]);
  mpfr_clear(D0); mpfr_clear(c1); mpfr_clear(lead); mpfr_clear(pi2);
  return bo;
}

int main(int argc, char **argv) {
  std::string out_json = (argc >= 2) ? argv[1] : "w4_agm_60k_100k_bench.json";
  const int dps_list[2] = {60000, 100000};
  std::vector<BenchOut> results;

  printf("=== Wave v151 W4 Pure-Real Bost-Mestre Richelot AGM 60k/100k Benchmark (threads=%d) ===\n",
         omp_get_max_threads());
  fflush(stdout);

  for (int d_idx = 0; d_idx < 2; ++d_idx) {
    int dps = dps_list[d_idx];
    for (int c = 0; c < 4; ++c) {
      BenchOut bo = benchmark_curve(CURVES[c], dps);
      results.push_back(bo);
      printf("  %-5s @ %6dd | total=%6.3fs (roots=%.3fs, agmA=%.3fs [%2d], agmB=%.3fs [%2d]) | |tau01-tau10|=%s (%.0f digs) | det=%.5f | RSS=%.1f MB\n",
             bo.curve.c_str(), bo.target_dps, bo.t_total_s, bo.t_roots_s,
             bo.t_agmA_s, bo.stepsA, bo.t_agmB_s, bo.stepsB,
             bo.riemann_err.c_str(), bo.riemann_digits, bo.det_im_tau, bo.peak_rss_mb);
      fflush(stdout);
    }
  }

  std::ofstream jf(out_json);
  jf << "{\n  \"wave\": \"v151\",\n  \"agent\": \"Wall-1 Kill Agent W4\",\n";
  jf << "  \"author\": \"Ethan Cheung (@Ethan-prog-netizen)\",\n  \"date\": \"2026-12-09\",\n";
  jf << "  \"algorithm\": \"Pure-Real Bost-Mestre Richelot AGM (RP^1 interval-nested pairing, OpenMP 2-thread)\",\n";
  jf << "  \"benchmarks\": [\n";
  for (size_t i = 0; i < results.size(); ++i) {
    const auto &b = results[i];
    jf << "    {\"curve\": \"" << b.curve << "\", \"target_dps\": " << b.target_dps
       << ", \"prec_bits\": " << b.prec_bits
       << ", \"t_roots_s\": " << b.t_roots_s
       << ", \"t_agmA_s\": " << b.t_agmA_s
       << ", \"t_agmB_s\": " << b.t_agmB_s
       << ", \"t_total_s\": " << b.t_total_s
       << ", \"steps_A\": " << b.stepsA
       << ", \"steps_B\": " << b.stepsB
       << ", \"riemann_symmetry_err\": \"" << b.riemann_err << "\""
       << ", \"riemann_verified_digits\": " << (long)std::floor(b.riemann_digits)
       << ", \"det_Im_tau\": " << b.det_im_tau
       << ", \"peak_rss_mb\": " << b.peak_rss_mb << "}"
       << (i + 1 < results.size() ? "," : "") << "\n";
  }
  jf << "  ]\n}\n";
  jf.close();
  printf("Saved %s!\n", out_json.c_str());
  return 0;
}
