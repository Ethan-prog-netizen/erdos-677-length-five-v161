// Wave v151 Wall-1 Kill Agent W4:
// Universal 100,000-Digit Pure-Real Bost-Mestre Richelot AGM +
// Adaptive High-Order O(r^{M+1}) Nodal Richelot-Isogeny Abel-Jacobi Engine
// Supports H_{3/2}, H_4, H_6, H_{12} with full-precision Riemann symmetry
// and independent rational-point Mordell-Weil cross-check certification.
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
#include <sstream>
#include <string>
#include <vector>

struct RatPt {
  std::string name;
  long num;
  long den;
  bool is_lim; // if true, x = (num/den)^(1/5)
};

struct XCheckSpec {
  std::string name;
  int pt_idx; // index into eval_pts
  long mw[6];
};

struct CurveConfig {
  std::string name;
  int rank;
  int64_t coeffs[7]; // ascending 0..6
  unsigned long sqrt_c6;
  int n_real_roots;
  double real_seeds[2];
  double cplx_seeds[3][2];
  // wR1 = w1_c[0]*res1[0] + w1_c[2]*res1[2], wR2 = w2_c[0]*res1[0] + w2_c[2]*res1[2]
  int w1_c0, w1_c2;
  int w2_c0, w2_c2;
  std::string gt650_path;
  std::string gt_zB_key;
  std::string gt_zPlim_key;
  // Basis finite points B_2 .. B_r (count = rank - 1), then P_lim^+, then cross-check points
  std::vector<RatPt> eval_pts; // idx 0 is ALWAYS inf^+ (handled specially)
  int plim_idx;
  std::vector<XCheckSpec> xchecks;
};

static CurveConfig make_curve_config(const std::string &cname) {
  CurveConfig C;
  if (cname == "H_3_2") {
    C.name = "H_3_2"; C.rank = 5;
    int64_t co[7] = {81, 96, 0, -300, 0, 96, 36};
    for (int i = 0; i < 7; ++i) C.coeffs[i] = co[i];
    C.sqrt_c6 = 6; C.n_real_roots = 0;
    C.cplx_seeds[0][0] = -2.0124266900; C.cplx_seeds[0][1] = 1.2729924935;
    C.cplx_seeds[1][0] = -0.3968468897; C.cplx_seeds[1][1] = 0.4286592220;
    C.cplx_seeds[2][0] =  1.0759402464; C.cplx_seeds[2][1] = 0.0719852605;
    C.w1_c0 = -1; C.w1_c2 = -1; C.w2_c0 = -1; C.w2_c2 = 0;
    C.gt650_path = "../../wave_v150/k10_lll1000/test_650d.json";
    C.gt_zB_key = "zB"; C.gt_zPlim_key = "z_Plim";
    C.eval_pts = {
      {"inf+", 0, 1, false},
      {"B2(-1)", -1, 1, false},
      {"B3(1)", 1, 1, false},
      {"B4(-2)", -2, 1, false},
      {"B5(2)", 2, 1, false},
      {"Plim((3/2)^1/5)", 3, 2, true},
      {"P_0", 0, 1, false},
      {"P_3_2", 3, 2, false},
      {"P_13_12", 13, 12, false}
    };
    C.plim_idx = 5;
    C.xchecks = {
      {"P_0",     6, {-2, -2, -2, 0,  0, 0}},
      {"P_3_2",   7, { 0,  1,  1, 1, -1, 0}},
      {"P_13_12", 8, {-5, -4, -4, 0,  0, 0}}
    };
  } else if (cname == "H_4") {
    C.name = "H_4"; C.rank = 5;
    int64_t co[7] = {144, 64, 0, -200, 0, 64, 9};
    for (int i = 0; i < 7; ++i) C.coeffs[i] = co[i];
    C.sqrt_c6 = 3; C.n_real_roots = 2;
    C.real_seeds[0] = -6.6040492811; C.real_seeds[1] = -2.1135739576;
    C.cplx_seeds[0][0] = -0.4576693007; C.cplx_seeds[0][1] = 0.6912280113;
    C.cplx_seeds[1][0] =  1.2609253645; C.cplx_seeds[1][1] = 0.2792455428;
    C.w1_c0 = -1; C.w1_c2 = 0; C.w2_c0 = -1; C.w2_c2 = -1;
    C.gt650_path = "../../wave_v150/k14_h6_h4_lll1000/test_h4_650d.json";
    C.gt_zB_key = "zB"; C.gt_zPlim_key = "z_Plim_pos";
    C.eval_pts = {
      {"inf+", 0, 1, false},
      {"B2(-1)", -1, 1, false},
      {"B3(1)", 1, 1, false},
      {"B4(-2)", -2, 1, false},
      {"B5(2)", 2, 1, false},
      {"Plim(4^1/5)", 4, 1, true},
      {"P_0", 0, 1, false},
      {"P_m1_2", -1, 2, false},
      {"P_1_2", 1, 2, false},
      {"P_4", 4, 1, false},
      {"P_14_11", 14, 11, false}
    };
    C.plim_idx = 5;
    C.xchecks = {
      {"P_0",     6, {-2, -2, -2,  0,  0, 0}},
      {"P_m1_2",  7, {-3, -1, -1, -1, -1, 0}},
      {"P_1_2",   8, { 3,  3,  3,  2,  0, 0}},
      {"P_4",     9, { 0,  1,  1,  1, -1, 0}},
      {"P_14_11",10, {-5, -4, -4, -1,  0, 0}}
    };
  } else if (cname == "H_6") {
    C.name = "H_6"; C.rank = 6;
    int64_t co[7] = {324, 96, 0, -300, 0, 96, 9};
    for (int i = 0; i < 7; ++i) C.coeffs[i] = co[i];
    C.sqrt_c6 = 3; C.n_real_roots = 2;
    C.real_seeds[0] = -10.3565127142; C.real_seeds[1] = -2.0143887076;
    C.cplx_seeds[0][0] = -0.4863994945; C.cplx_seeds[0][1] = 0.8103506440;
    C.cplx_seeds[1][0] =  1.3385168720; C.cplx_seeds[1][1] = 0.3744510140;
    C.w1_c0 = 1; C.w1_c2 = 0; C.w2_c0 = 1; C.w2_c2 = 1;
    C.gt650_path = "../../wave_v150/k14_h6_h4_lll1000/test_h6_650d.json";
    C.gt_zB_key = "zB"; C.gt_zPlim_key = "z_Plim_pos";
    C.eval_pts = {
      {"inf+", 0, 1, false},
      {"B2(-1)", -1, 1, false},
      {"B3(1)", 1, 1, false},
      {"B4(-2)", -2, 1, false},
      {"B5(2)", 2, 1, false},
      {"B6(-1/2)", -1, 2, false},
      {"Plim(6^1/5)", 6, 1, true},
      {"P_0", 0, 1, false},
      {"P_1_2", 1, 2, false},
      {"P_4_3", 4, 3, false},
      {"P_6", 6, 1, false},
      {"P_7_5", 7, 5, false}
    };
    C.plim_idx = 6;
    C.xchecks = {
      {"P_0",   7, {-2, -2, -2, 0,  0,  0}},
      {"P_1_2", 8, { 0,  2,  2, 1, -1, -1}},
      {"P_4_3", 9, {-2, -3, -3, 0,  1,  1}},
      {"P_6",  10, { 0,  1,  1, 1, -1,  0}},
      {"P_7_5",11, { 3,  4,  3, 1, -1,  0}}
    };
  } else if (cname == "H_12") {
    C.name = "H_12"; C.rank = 6;
    int64_t co[7] = {1296, 192, 0, -600, 0, 192, 9};
    for (int i = 0; i < 7; ++i) C.coeffs[i] = co[i];
    C.sqrt_c6 = 3; C.n_real_roots = 2;
    C.real_seeds[0] = -21.1848606795; C.real_seeds[1] = -2.0210866879;
    C.cplx_seeds[0][0] = -0.5409655920; C.cplx_seeds[0][1] = 1.0313521225;
    C.cplx_seeds[1][0] =  1.4772726090; C.cplx_seeds[1][1] = 0.5452449746;
    C.w1_c0 = -1; C.w1_c2 = 0; C.w2_c0 = -1; C.w2_c2 = -1;
    C.gt650_path = "../../wave_v150/k15_agm_h12_kill/test_h12_650d.json";
    C.gt_zB_key = "z_B"; C.gt_zPlim_key = "z_P_lim";
    C.eval_pts = {
      {"inf+", 0, 1, false},
      {"B2(-1)", -1, 1, false},
      {"B3(1)", 1, 1, false},
      {"B4(-2)", -2, 1, false},
      {"B5(2)", 2, 1, false},
      {"B6(-1/2)", -1, 2, false},
      {"Plim(12^1/5)", 12, 1, true},
      {"P_0", 0, 1, false},
      {"P_1_2", 1, 2, false},
      {"P_4", 4, 1, false},
      {"P_m1_7", -1, 7, false},
      {"P_8_5", 8, 5, false},
      {"P_12", 12, 1, false}
    };
    C.plim_idx = 6;
    C.xchecks = {
      {"P_0",    7, {-2, -2, -2,  0,  0,  0}},
      {"P_1_2",  8, {-1,  2,  2, -1, -1, -1}},
      {"P_4",    9, {-1,  0,  2,  0,  0, -1}},
      {"P_m1_7",10, { 2,  2,  4,  1,  1, -1}},
      {"P_8_5", 11, {-2, -1, -2, -1, -1,  0}},
      {"P_12",  12, {-1,  1,  1, -1, -1,  0}}
    };
  } else {
    fprintf(stderr, "Unknown curve: %s\n", cname.c_str());
    std::exit(1);
  }
  return C;
}

static long get_peak_rss_kb() {
  std::ifstream f("/proc/self/status");
  std::string line;
  while (std::getline(f, line)) {
    if (line.rfind("VmHWM:", 0) == 0) {
      long kb = 0; sscanf(line.c_str() + 6, "%ld", &kb); return kb;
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

static std::vector<std::string> extract_json_strings_after(const std::string &txt, const std::string &key, int count) {
  size_t pos = txt.find("\"" + key + "\"");
  if (pos == std::string::npos) {
    fprintf(stderr, "Missing JSON key: %s\n", key.c_str());
    std::exit(1);
  }
  pos = txt.find('[', pos);
  std::vector<std::string> out;
  while ((int)out.size() < count) {
    size_t q1 = txt.find('"', pos);
    size_t q2 = txt.find('"', q1 + 1);
    out.push_back(txt.substr(q1 + 1, q2 - q1 - 1));
    pos = q2 + 1;
  }
  return out;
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
  Quad() { mpfr_init2(a, 64); mpfr_init2(b, 64); mpfr_init2(c, 64); }
  explicit Quad(mpfr_prec_t p) { mpfr_init2(a, p); mpfr_init2(b, p); mpfr_init2(c, p); }
  ~Quad() { mpfr_clear(a); mpfr_clear(b); mpfr_clear(c); }
  void set_prec(mpfr_prec_t p) { mpfr_set_prec(a, p); mpfr_set_prec(b, p); mpfr_set_prec(c, p); }
  void copy_from(const Quad &o) {
    mpfr_set(a, o.a, MPFR_RNDN); mpfr_set(b, o.b, MPFR_RNDN); mpfr_set(c, o.c, MPFR_RNDN);
  }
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

static void build_init_quads(const CurveConfig &C, Quad &P0, Quad &P1, Quad &P2, mpfr_prec_t prec) {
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
}

struct RichelotStep {
  mpfr_prec_t prec;
  mpfr_t c_cur, c_next, D;
  Quad G[3], H[3];
  mpfr_t F_next[7];
  mpfr_t pu[3], pv[3];
  explicit RichelotStep(mpfr_prec_t p) : prec(p) {
    mpfr_init2(c_cur, p); mpfr_init2(c_next, p); mpfr_init2(D, p);
    for (int k = 0; k < 3; ++k) {
      G[k].set_prec(p); H[k].set_prec(p);
      mpfr_init2(pu[k], p); mpfr_init2(pv[k], p);
    }
    for (int k = 0; k < 7; ++k) mpfr_init2(F_next[k], p);
  }
  ~RichelotStep() {
    mpfr_clear(c_cur); mpfr_clear(c_next); mpfr_clear(D);
    for (int k = 0; k < 3; ++k) { mpfr_clear(pu[k]); mpfr_clear(pv[k]); }
    for (int k = 0; k < 7; ++k) mpfr_clear(F_next[k]);
  }
};

static void build_sextic(mpfr_t F[7], mpfr_srcptr c_next, mpfr_t all6[6], mpfr_prec_t prec) {
  mpfr_t tmp; mpfr_init2(tmp, prec);
  mpfr_set(F[0], c_next, MPFR_RNDN);
  for (int k = 1; k < 7; ++k) mpfr_set_ui(F[k], 0, MPFR_RNDN);
  for (int i = 0; i < 6; ++i) {
    for (int k = i + 1; k >= 1; --k) {
      mpfr_mul(tmp, F[k], all6[i], MPFR_RNDN);
      mpfr_sub(F[k], F[k - 1], tmp, MPFR_RNDN);
    }
    mpfr_mul(F[0], F[0], all6[i], MPFR_RNDN);
    mpfr_neg(F[0], F[0], MPFR_RNDN);
  }
  mpfr_clear(tmp);
}

static void quad_eval_c(mpc_ptr out, const Quad &Q, mpc_srcptr x) {
  mpc_mul_fr(out, x, Q.a, MPC_RNDNN);
  mpfr_add(out->re, out->re, Q.b, MPFR_RNDN);
  mpc_mul(out, out, x, MPC_RNDNN);
  mpfr_add(out->re, out->re, Q.c, MPFR_RNDN);
}

static void push_point_richelot_c(
    mpc_srcptr x, mpc_srcptr y,
    const RichelotStep &st,
    mpc_ptr xp1, mpc_ptr yp1, mpc_ptr xp2, mpc_ptr yp2,
    mpfr_prec_t prec) {
  mpc_t g0, g1, qa, qb, qc, disc, denom, h0v, tmp;
  mpc_init2(g0, prec); mpc_init2(g1, prec);
  mpc_init2(qa, prec); mpc_init2(qb, prec); mpc_init2(qc, prec);
  mpc_init2(disc, prec); mpc_init2(denom, prec); mpc_init2(h0v, prec); mpc_init2(tmp, prec);

  quad_eval_c(g0, st.G[0], x);
  quad_eval_c(g1, st.G[1], x);

  mpc_mul_fr(qa, g0, st.H[0].a, MPC_RNDNN); mpc_mul_fr(tmp, g1, st.H[1].a, MPC_RNDNN); mpc_add(qa, qa, tmp, MPC_RNDNN);
  mpc_mul_fr(qb, g0, st.H[0].b, MPC_RNDNN); mpc_mul_fr(tmp, g1, st.H[1].b, MPC_RNDNN); mpc_add(qb, qb, tmp, MPC_RNDNN);
  mpc_mul_fr(qc, g0, st.H[0].c, MPC_RNDNN); mpc_mul_fr(tmp, g1, st.H[1].c, MPC_RNDNN); mpc_add(qc, qc, tmp, MPC_RNDNN);

  mpc_mul(disc, qb, qb, MPC_RNDNN);
  mpc_mul(tmp, qa, qc, MPC_RNDNN);
  mpfr_mul_2si(tmp->re, tmp->re, 2, MPFR_RNDN); mpfr_mul_2si(tmp->im, tmp->im, 2, MPFR_RNDN);
  mpc_sub(disc, disc, tmp, MPC_RNDNN);
  mpc_sqrt(disc, disc, MPC_RNDNN);

  mpc_set(denom, qa, MPC_RNDNN);
  mpfr_mul_2si(denom->re, denom->re, 1, MPFR_RNDN); mpfr_mul_2si(denom->im, denom->im, 1, MPFR_RNDN);

  mpc_neg(tmp, qb, MPC_RNDNN);
  mpc_sub(xp1, tmp, disc, MPC_RNDNN); mpc_div(xp1, xp1, denom, MPC_RNDNN);
  mpc_add(xp2, tmp, disc, MPC_RNDNN); mpc_div(xp2, xp2, denom, MPC_RNDNN);

  quad_eval_c(h0v, st.H[0], xp1);
  mpc_sub(tmp, x, xp1, MPC_RNDNN);
  mpc_mul_fr(yp1, g0, st.c_cur, MPC_RNDNN);
  mpc_mul(yp1, yp1, h0v, MPC_RNDNN);
  mpc_mul(yp1, yp1, tmp, MPC_RNDNN);
  mpc_div(yp1, yp1, y, MPC_RNDNN);

  quad_eval_c(h0v, st.H[0], xp2);
  mpc_sub(tmp, x, xp2, MPC_RNDNN);
  mpc_mul_fr(yp2, g0, st.c_cur, MPC_RNDNN);
  mpc_mul(yp2, yp2, h0v, MPC_RNDNN);
  mpc_mul(yp2, yp2, tmp, MPC_RNDNN);
  mpc_div(yp2, yp2, y, MPC_RNDNN);

  mpc_clear(g0); mpc_clear(g1); mpc_clear(qa); mpc_clear(qb); mpc_clear(qc);
  mpc_clear(disc); mpc_clear(denom); mpc_clear(h0v); mpc_clear(tmp);
}

static void push_inf_plus_step0_c(
    const RichelotStep &st,
    unsigned long sqrt_c6,
    mpc_ptr xp1, mpc_ptr yp1, mpc_ptr xp2, mpc_ptr yp2,
    mpfr_prec_t prec) {
  mpc_t qa, qb, qc, disc, denom, h0v, tmp;
  mpc_init2(qa, prec); mpc_init2(qb, prec); mpc_init2(qc, prec);
  mpc_init2(disc, prec); mpc_init2(denom, prec); mpc_init2(h0v, prec); mpc_init2(tmp, prec);
  mpfr_t ra, rb, rc, rzero;
  mpfr_init2(ra, prec); mpfr_init2(rb, prec); mpfr_init2(rc, prec); mpfr_init2(rzero, prec);
  mpfr_set_ui(rzero, 0, MPFR_RNDN);
  mpfr_add(ra, st.H[0].a, st.H[1].a, MPFR_RNDN);
  mpfr_add(rb, st.H[0].b, st.H[1].b, MPFR_RNDN);
  mpfr_add(rc, st.H[0].c, st.H[1].c, MPFR_RNDN);
  mpc_set_fr_fr(qa, ra, rzero, MPC_RNDNN);
  mpc_set_fr_fr(qb, rb, rzero, MPC_RNDNN);
  mpc_set_fr_fr(qc, rc, rzero, MPC_RNDNN);

  mpc_mul(disc, qb, qb, MPC_RNDNN);
  mpc_mul(tmp, qa, qc, MPC_RNDNN);
  mpfr_mul_2si(tmp->re, tmp->re, 2, MPFR_RNDN); mpfr_mul_2si(tmp->im, tmp->im, 2, MPFR_RNDN);
  mpc_sub(disc, disc, tmp, MPC_RNDNN);
  mpc_sqrt(disc, disc, MPC_RNDNN);

  mpc_set(denom, qa, MPC_RNDNN);
  mpfr_mul_2si(denom->re, denom->re, 1, MPFR_RNDN); mpfr_mul_2si(denom->im, denom->im, 1, MPFR_RNDN);

  mpc_neg(tmp, qb, MPC_RNDNN);
  mpc_sub(xp1, tmp, disc, MPC_RNDNN); mpc_div(xp1, xp1, denom, MPC_RNDNN);
  mpc_add(xp2, tmp, disc, MPC_RNDNN); mpc_div(xp2, xp2, denom, MPC_RNDNN);

  quad_eval_c(h0v, st.H[0], xp1);
  mpfr_mul_ui(yp1->re, h0v->re, sqrt_c6, MPFR_RNDN);
  mpfr_mul_ui(yp1->im, h0v->im, sqrt_c6, MPFR_RNDN);
  quad_eval_c(h0v, st.H[0], xp2);
  mpfr_mul_ui(yp2->re, h0v->re, sqrt_c6, MPFR_RNDN);
  mpfr_mul_ui(yp2->im, h0v->im, sqrt_c6, MPFR_RNDN);

  mpfr_clear(ra); mpfr_clear(rb); mpfr_clear(rc); mpfr_clear(rzero);
  mpc_clear(qa); mpc_clear(qb); mpc_clear(qc);
  mpc_clear(disc); mpc_clear(denom); mpc_clear(h0v); mpc_clear(tmp);
}

static void cantor_reduce_4_to_2_c(
    mpc_t px[4], mpc_t py[4],
    const mpfr_t F[7],
    mpc_t ox[2], mpc_t oy[2],
    mpfr_prec_t prec) {
  mpc_t u[5], v[4], v2[7], diff[7], unew[3], vnew[2], num[4], den, fac, tmp, disc;
  for (int i = 0; i < 5; ++i) mpc_init2(u[i], prec);
  for (int i = 0; i < 4; ++i) { mpc_init2(v[i], prec); mpc_set_si(v[i], 0, MPC_RNDNN); mpc_init2(num[i], prec); }
  for (int i = 0; i < 7; ++i) { mpc_init2(v2[i], prec); mpc_set_si(v2[i], 0, MPC_RNDNN); mpc_init2(diff[i], prec); }
  for (int i = 0; i < 3; ++i) mpc_init2(unew[i], prec);
  for (int i = 0; i < 2; ++i) mpc_init2(vnew[i], prec);
  mpc_init2(den, prec); mpc_init2(fac, prec); mpc_init2(tmp, prec); mpc_init2(disc, prec);

  mpc_set_si(u[0], 1, MPC_RNDNN);
  for (int k = 1; k < 5; ++k) mpc_set_si(u[k], 0, MPC_RNDNN);
  for (int i = 0; i < 4; ++i) {
    for (int k = i + 1; k >= 1; --k) {
      mpc_mul(tmp, u[k], px[i], MPC_RNDNN);
      mpc_sub(u[k], u[k - 1], tmp, MPC_RNDNN);
    }
    mpc_mul(u[0], u[0], px[i], MPC_RNDNN); mpc_neg(u[0], u[0], MPC_RNDNN);
  }

  for (int i = 0; i < 4; ++i) {
    mpc_set_si(num[0], 1, MPC_RNDNN);
    for (int k = 1; k < 4; ++k) mpc_set_si(num[k], 0, MPC_RNDNN);
    mpc_set_si(den, 1, MPC_RNDNN);
    int deg = 0;
    for (int j = 0; j < 4; ++j) {
      if (j == i) continue;
      for (int k = deg + 1; k >= 1; --k) {
        mpc_mul(tmp, num[k], px[j], MPC_RNDNN);
        mpc_sub(num[k], num[k - 1], tmp, MPC_RNDNN);
      }
      mpc_mul(num[0], num[0], px[j], MPC_RNDNN); mpc_neg(num[0], num[0], MPC_RNDNN);
      mpc_sub(tmp, px[i], px[j], MPC_RNDNN);
      mpc_mul(den, den, tmp, MPC_RNDNN);
      ++deg;
    }
    mpc_div(fac, py[i], den, MPC_RNDNN);
    for (int k = 0; k < 4; ++k) {
      mpc_mul(tmp, num[k], fac, MPC_RNDNN);
      mpc_add(v[k], v[k], tmp, MPC_RNDNN);
    }
  }

  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j) {
      mpc_mul(tmp, v[i], v[j], MPC_RNDNN);
      mpc_add(v2[i + j], v2[i + j], tmp, MPC_RNDNN);
    }
  for (int i = 0; i < 7; ++i) {
    mpfr_sub(diff[i]->re, F[i], v2[i]->re, MPFR_RNDN);
    mpfr_neg(diff[i]->im, v2[i]->im, MPFR_RNDN);
  }

  for (int i = 6; i >= 4; --i) {
    mpc_set(unew[i - 4], diff[i], MPC_RNDNN);
    for (int j = 0; j <= 4; ++j) {
      mpc_mul(tmp, unew[i - 4], u[j], MPC_RNDNN);
      mpc_sub(diff[i - 4 + j], diff[i - 4 + j], tmp, MPC_RNDNN);
    }
  }
  mpc_div(unew[0], unew[0], unew[2], MPC_RNDNN);
  mpc_div(unew[1], unew[1], unew[2], MPC_RNDNN);
  mpc_set_si(unew[2], 1, MPC_RNDNN);

  mpc_t vr[4];
  for (int i = 0; i < 4; ++i) { mpc_init2(vr[i], prec); mpc_set(vr[i], v[i], MPC_RNDNN); }
  for (int i = 3; i >= 2; --i) {
    mpc_set(fac, vr[i], MPC_RNDNN);
    for (int j = 0; j <= 2; ++j) {
      mpc_mul(tmp, fac, unew[j], MPC_RNDNN);
      mpc_sub(vr[i - 2 + j], vr[i - 2 + j], tmp, MPC_RNDNN);
    }
  }
  mpc_neg(vnew[0], vr[0], MPC_RNDNN);
  mpc_neg(vnew[1], vr[1], MPC_RNDNN);
  for (int i = 0; i < 4; ++i) mpc_clear(vr[i]);

  mpc_mul(disc, unew[1], unew[1], MPC_RNDNN);
  mpc_set(tmp, unew[0], MPC_RNDNN);
  mpfr_mul_2si(tmp->re, tmp->re, 2, MPFR_RNDN); mpfr_mul_2si(tmp->im, tmp->im, 2, MPFR_RNDN);
  mpc_sub(disc, disc, tmp, MPC_RNDNN);
  mpc_sqrt(disc, disc, MPC_RNDNN);

  mpc_neg(tmp, unew[1], MPC_RNDNN);
  mpc_sub(ox[0], tmp, disc, MPC_RNDNN);
  mpfr_mul_2si(ox[0]->re, ox[0]->re, -1, MPFR_RNDN); mpfr_mul_2si(ox[0]->im, ox[0]->im, -1, MPFR_RNDN);
  mpc_add(ox[1], tmp, disc, MPC_RNDNN);
  mpfr_mul_2si(ox[1]->re, ox[1]->re, -1, MPFR_RNDN); mpfr_mul_2si(ox[1]->im, ox[1]->im, -1, MPFR_RNDN);

  mpc_mul(oy[0], vnew[1], ox[0], MPC_RNDNN); mpc_add(oy[0], oy[0], vnew[0], MPC_RNDNN);
  mpc_mul(oy[1], vnew[1], ox[1], MPC_RNDNN); mpc_add(oy[1], oy[1], vnew[0], MPC_RNDNN);

  for (int i = 0; i < 5; ++i) mpc_clear(u[i]);
  for (int i = 0; i < 4; ++i) { mpc_clear(v[i]); mpc_clear(num[i]); }
  for (int i = 0; i < 7; ++i) { mpc_clear(v2[i]); mpc_clear(diff[i]); }
  for (int i = 0; i < 3; ++i) mpc_clear(unew[i]);
  for (int i = 0; i < 2; ++i) mpc_clear(vnew[i]);
  mpc_clear(den); mpc_clear(fac); mpc_clear(tmp); mpc_clear(disc);
}

// High-Order O(r^{nodal_deg+1}) Closed-Form Nodal Abel-Jacobi Evaluator!
static void eval_from_pts1_high_order(
    mpc_srcptr x1a, mpc_srcptr y1a, mpc_srcptr x1b, mpc_srcptr y1b,
    const std::vector<RichelotStep *> &chain,
    int nodal_deg,
    mpfr_prec_t prec,
    mpfr_ptr out_z0, mpfr_ptr out_z1) {
  mpc_t cx[2], cy[2], nx[4], ny[4];
  for (int i = 0; i < 2; ++i) { mpc_init2(cx[i], prec); mpc_init2(cy[i], prec); }
  for (int i = 0; i < 4; ++i) { mpc_init2(nx[i], prec); mpc_init2(ny[i], prec); }
  mpc_set(cx[0], x1a, MPC_RNDNN); mpc_set(cy[0], y1a, MPC_RNDNN);
  mpc_set(cx[1], x1b, MPC_RNDNN); mpc_set(cy[1], y1b, MPC_RNDNN);

  for (size_t st = 1; st < chain.size(); ++st) {
    push_point_richelot_c(cx[0], cy[0], *chain[st], nx[0], ny[0], nx[1], ny[1], prec);
    push_point_richelot_c(cx[1], cy[1], *chain[st], nx[2], ny[2], nx[3], ny[3], prec);
    cantor_reduce_4_to_2_c(nx, ny, chain[st]->F_next, cx, cy, prec);
  }

  const RichelotStep &fin = *chain.back();
  mpfr_t alphas[3], rads[3], sC, xi, theta, c_th, prod_other, denom, diff, tmp, t2;
  for (int k = 0; k < 3; ++k) {
    mpfr_init2(alphas[k], prec); mpfr_init2(rads[k], prec);
    mpfr_srcptr u = (mpfr_cmp(fin.pu[k], fin.pv[k]) <= 0) ? fin.pu[k] : fin.pv[k];
    mpfr_srcptr v = (mpfr_cmp(fin.pu[k], fin.pv[k]) <= 0) ? fin.pv[k] : fin.pu[k];
    mpfr_add(alphas[k], u, v, MPFR_RNDN); mpfr_mul_2si(alphas[k], alphas[k], -1, MPFR_RNDN);
    mpfr_sub(rads[k], v, u, MPFR_RNDN); mpfr_mul_2si(rads[k], rads[k], -1, MPFR_RNDN);
  }
  mpfr_init2(sC, prec); mpfr_neg(sC, fin.c_next, MPFR_RNDN); mpfr_sqrt(sC, sC, MPFR_RNDN);
  mpfr_init2(xi, prec); mpfr_init2(theta, prec); mpfr_init2(c_th, prec);
  mpfr_init2(prod_other, prec); mpfr_init2(denom, prec); mpfr_init2(diff, prec);
  mpfr_init2(tmp, prec); mpfr_init2(t2, prec);

  std::vector<mpfr_t> Q(nodal_deg + 1), Fm(nodal_deg + 1), Qtmp(nodal_deg + 1), In(nodal_deg + 2);
  for (int i = 0; i <= nodal_deg; ++i) { mpfr_init2(Q[i], prec); mpfr_init2(Fm[i], prec); mpfr_init2(Qtmp[i], prec); }
  for (int i = 0; i <= nodal_deg + 1; ++i) mpfr_init2(In[i], prec);

  mpfr_t eps, delta, d2, cp, d2p, bcoef, ep, xip, sum0, sum1;
  mpfr_init2(eps, prec); mpfr_init2(delta, prec); mpfr_init2(d2, prec);
  mpfr_init2(cp, prec); mpfr_init2(d2p, prec); mpfr_init2(bcoef, prec);
  mpfr_init2(ep, prec); mpfr_init2(xip, prec); mpfr_init2(sum0, prec); mpfr_init2(sum1, prec);

  mpfr_set_ui(out_z0, 0, MPFR_RNDN);
  mpfr_set_ui(out_z1, 0, MPFR_RNDN);

  for (int p = 0; p < 2; ++p) {
    int best_k = 0;
    double best_d = 1e300;
    for (int k = 0; k < 3; ++k) {
      mpfr_sub(diff, cx[p]->re, alphas[k], MPFR_RNDN);
      double d = std::abs(mpfr_get_d(diff, MPFR_RNDN));
      if (d < best_d) { best_d = d; best_k = k; }
    }
    int k = best_k;
    mpfr_sub(xi, cx[p]->re, alphas[k], MPFR_RNDN);
    mpfr_div(xi, xi, rads[k], MPFR_RNDN);
    mpfr_asin(theta, xi, MPFR_RNDN);
    mpfr_sqr(tmp, xi, MPFR_RNDN);
    mpfr_ui_sub(tmp, 1, tmp, MPFR_RNDN);
    mpfr_sqrt(c_th, tmp, MPFR_RNDN);

    // Build Q(s) = prod_{m != k} F_m(s) truncated at degree nodal_deg
    mpfr_set_ui(Q[0], 1, MPFR_RNDN);
    for (int i = 1; i <= nodal_deg; ++i) mpfr_set_ui(Q[i], 0, MPFR_RNDN);
    mpfr_set_ui(prod_other, 1, MPFR_RNDN);

    for (int m = 0; m < 3; ++m) {
      if (m == k) continue;
      mpfr_sub(diff, alphas[k], alphas[m], MPFR_RNDN);
      mpfr_abs(tmp, diff, MPFR_RNDN);
      mpfr_mul(prod_other, prod_other, tmp, MPFR_RNDN);

      mpfr_div(eps, rads[k], diff, MPFR_RNDN);
      mpfr_div(delta, rads[m], diff, MPFR_RNDN);
      mpfr_sqr(d2, delta, MPFR_RNDN);

      for (int i = 0; i <= nodal_deg; ++i) mpfr_set_ui(Fm[i], 0, MPFR_RNDN);
      mpfr_set_ui(cp, 1, MPFR_RNDN);
      mpfr_set_ui(d2p, 1, MPFR_RNDN);
      for (int pw = 0; 2 * pw <= nodal_deg; ++pw) {
        mpfr_set_ui(bcoef, 1, MPFR_RNDN);
        mpfr_set_ui(ep, 1, MPFR_RNDN);
        mpfr_mul(t2, cp, d2p, MPFR_RNDN);
        int jmax = nodal_deg - 2 * pw;
        for (int j = 0; j <= jmax; ++j) {
          mpfr_mul(tmp, t2, bcoef, MPFR_RNDN);
          mpfr_mul(tmp, tmp, ep, MPFR_RNDN);
          mpfr_add(Fm[j], Fm[j], tmp, MPFR_RNDN);
          if (j < jmax) {
            mpfr_mul_ui(bcoef, bcoef, (unsigned long)(j + 1 + 2 * pw), MPFR_RNDN);
            mpfr_div_ui(bcoef, bcoef, (unsigned long)(j + 1), MPFR_RNDN);
            mpfr_mul(ep, ep, eps, MPFR_RNDN);
            mpfr_neg(ep, ep, MPFR_RNDN);
          }
        }
        mpfr_mul_ui(cp, cp, (unsigned long)(2 * pw + 1), MPFR_RNDN);
        mpfr_div_ui(cp, cp, (unsigned long)(2 * pw + 2), MPFR_RNDN);
        mpfr_mul(d2p, d2p, d2, MPFR_RNDN);
      }

      // Multiply Q = Q * Fm mod s^{nodal_deg+1}
      for (int i = 0; i <= nodal_deg; ++i) mpfr_set_ui(Qtmp[i], 0, MPFR_RNDN);
      for (int i = 0; i <= nodal_deg; ++i) {
        if (mpfr_zero_p(Q[i])) continue;
        for (int j = 0; i + j <= nodal_deg; ++j) {
          mpfr_fma(Qtmp[i + j], Q[i], Fm[j], Qtmp[i + j], MPFR_RNDN);
        }
      }
      for (int i = 0; i <= nodal_deg; ++i) mpfr_set(Q[i], Qtmp[i], MPFR_RNDN);
    }

    // Exact integrals I_n(theta) = int_0^theta sin^n(t) dt
    mpfr_set(In[0], theta, MPFR_RNDN);
    mpfr_neg(In[1], c_th, MPFR_RNDN);
    mpfr_set(xip, xi, MPFR_RNDN);
    for (int n = 2; n <= nodal_deg + 1; ++n) {
      mpfr_mul(tmp, xip, c_th, MPFR_RNDN);
      mpfr_neg(tmp, tmp, MPFR_RNDN);
      mpfr_mul_ui(t2, In[n - 2], (unsigned long)(n - 1), MPFR_RNDN);
      mpfr_add(tmp, tmp, t2, MPFR_RNDN);
      mpfr_div_ui(In[n], tmp, (unsigned long)n, MPFR_RNDN);
      mpfr_mul(xip, xip, xi, MPFR_RNDN);
    }

    mpfr_set_ui(sum0, 0, MPFR_RNDN);
    mpfr_set_ui(sum1, 0, MPFR_RNDN);
    for (int n = 0; n <= nodal_deg; ++n) {
      mpfr_fma(sum0, Q[n], In[n], sum0, MPFR_RNDN);
      mpfr_mul(tmp, alphas[k], In[n], MPFR_RNDN);
      mpfr_fma(tmp, rads[k], In[n + 1], tmp, MPFR_RNDN);
      mpfr_fma(sum1, Q[n], tmp, sum1, MPFR_RNDN);
    }

    mpfr_mul(denom, sC, prod_other, MPFR_RNDN);
    mpfr_div(sum0, sum0, denom, MPFR_RNDN);
    mpfr_div(sum1, sum1, denom, MPFR_RNDN);

    int sgn = (mpfr_sgn(cy[p]->re) >= 0) ? 1 : -1;
    if (sgn > 0) {
      mpfr_add(out_z0, out_z0, sum0, MPFR_RNDN);
      mpfr_add(out_z1, out_z1, sum1, MPFR_RNDN);
    } else {
      mpfr_sub(out_z0, out_z0, sum0, MPFR_RNDN);
      mpfr_sub(out_z1, out_z1, sum1, MPFR_RNDN);
    }
  }

  for (int i = 0; i <= nodal_deg; ++i) { mpfr_clear(Q[i]); mpfr_clear(Fm[i]); mpfr_clear(Qtmp[i]); }
  for (int i = 0; i <= nodal_deg + 1; ++i) mpfr_clear(In[i]);
  mpfr_clear(eps); mpfr_clear(delta); mpfr_clear(d2); mpfr_clear(cp);
  mpfr_clear(d2p); mpfr_clear(bcoef); mpfr_clear(ep); mpfr_clear(xip);
  mpfr_clear(sum0); mpfr_clear(sum1);
  for (int k = 0; k < 3; ++k) { mpfr_clear(alphas[k]); mpfr_clear(rads[k]); }
  mpfr_clear(sC); mpfr_clear(xi); mpfr_clear(theta); mpfr_clear(c_th);
  mpfr_clear(prod_other); mpfr_clear(denom); mpfr_clear(diff); mpfr_clear(tmp); mpfr_clear(t2);
  for (int i = 0; i < 2; ++i) { mpc_clear(cx[i]); mpc_clear(cy[i]); }
  for (int i = 0; i < 4; ++i) { mpc_clear(nx[i]); mpc_clear(ny[i]); }
}

int main(int argc, char **argv) {
  if (argc < 4) {
    fprintf(stderr, "Usage: %s <curve:H_3_2|H_4|H_6|H_12> <target_dps> <out.json>\n", argv[0]);
    return 1;
  }
  CurveConfig C = make_curve_config(argv[1]);
  int target_dps = std::atoi(argv[2]);
  std::string out_json = argv[3];

  auto t_global0 = std::chrono::steady_clock::now();

  // Step 1: Full Period Matrix via Pure-Real Bost-Mestre Richelot AGM + record shift=1 gap schedule!
  int agm_dps = target_dps + 250;
  mpfr_prec_t agm_prec = (mpfr_prec_t)std::ceil(agm_dps * 3.3219280948873626) + 128;

  auto t_agm0 = std::chrono::steady_clock::now();
  Quad P0a(agm_prec), P1a(agm_prec), P2a(agm_prec);
  build_init_quads(C, P0a, P1a, P2a, agm_prec);

  Quad Q0a(agm_prec), Q1a(agm_prec), Q2a(agm_prec);
  quad_bracket(Q0a, P1a, P2a, agm_prec);
  quad_bracket(Q1a, P2a, P0a, agm_prec);
  quad_bracket(Q2a, P0a, P1a, agm_prec);
  mpfr_t D0, c1, lead, pi2;
  mpfr_init2(D0, agm_prec); mpfr_init2(c1, agm_prec); mpfr_init2(lead, agm_prec); mpfr_init2(pi2, agm_prec);
  mpfr_const_pi(pi2, MPFR_RNDN); mpfr_mul_2si(pi2, pi2, 1, MPFR_RNDN);
  quad_det3(D0, P0a, P1a, P2a, agm_prec);
  mpfr_mul(lead, Q0a.a, Q1a.a, MPFR_RNDN); mpfr_mul(lead, lead, Q2a.a, MPFR_RNDN);
  mpfr_div(c1, lead, D0, MPFR_RNDN); mpfr_abs(c1, c1, MPFR_RNDN);
  mpfr_mul_ui(c1, c1, (unsigned long)C.coeffs[6], MPFR_RNDN);
  mpfr_mul_2si(c1, c1, -2, MPFR_RNDN);

  mpfr_t rs1[6];
  for (int i = 0; i < 6; ++i) mpfr_init2(rs1[i], agm_prec);
  quad_roots_real(Q0a, rs1[0], rs1[1], agm_prec);
  quad_roots_real(Q1a, rs1[2], rs1[3], agm_prec);
  quad_roots_real(Q2a, rs1[4], rs1[5], agm_prec);
  for (int i = 0; i < 6; ++i)
    for (int j = i + 1; j < 6; ++j)
      if (mpfr_cmp(rs1[i], rs1[j]) > 0) mpfr_swap(rs1[i], rs1[j]);

  std::vector<double> shift1_neg_log10_gaps;
  auto run_agm = [&](int shift, mpfr_t res[3][2]) -> int {
    mpfr_t pu[3], pv[3], all6[6], c_cur, D, sC, prod, diff, max_gap, tmp;
    for (int i = 0; i < 3; ++i) { mpfr_init2(pu[i], agm_prec); mpfr_init2(pv[i], agm_prec); }
    for (int i = 0; i < 6; ++i) mpfr_init2(all6[i], agm_prec);
    mpfr_init2(c_cur, agm_prec); mpfr_init2(D, agm_prec); mpfr_init2(sC, agm_prec);
    mpfr_init2(prod, agm_prec); mpfr_init2(diff, agm_prec); mpfr_init2(max_gap, agm_prec); mpfr_init2(tmp, agm_prec);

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

    Quad G0(agm_prec), G1(agm_prec), G2(agm_prec), H0(agm_prec), H1(agm_prec), H2(agm_prec);
    int steps = 0;
    for (int it = 0; it < 30; ++it) {
      steps = it + 1;
      make_quad_real(G0, pu[0], pv[0]); make_quad_real(G1, pu[1], pv[1]); make_quad_real(G2, pu[2], pv[2]);
      quad_bracket(H0, G1, G2, agm_prec); quad_bracket(H1, G2, G0, agm_prec); quad_bracket(H2, G0, G1, agm_prec);
      quad_det3(D, G0, G1, G2, agm_prec);
      mpfr_mul(tmp, H0.a, H1.a, MPFR_RNDN); mpfr_mul(tmp, tmp, H2.a, MPFR_RNDN);
      mpfr_div(tmp, tmp, D, MPFR_RNDN); mpfr_abs(tmp, tmp, MPFR_RNDN);
      mpfr_mul_2si(tmp, tmp, -2, MPFR_RNDN);
      mpfr_mul(c_cur, c_cur, tmp, MPFR_RNDN);

      quad_roots_real(H0, all6[0], all6[1], agm_prec);
      quad_roots_real(H1, all6[2], all6[3], agm_prec);
      quad_roots_real(H2, all6[4], all6[5], agm_prec);
      for (int i = 0; i < 6; ++i)
        for (int j = i + 1; j < 6; ++j)
          if (mpfr_cmp(all6[i], all6[j]) > 0) mpfr_swap(all6[i], all6[j]);

      int e_in = 0, o_in = 0;
      const int ev[3][2] = {{0,1},{2,3},{4,5}};
      const int od[3][2] = {{1,2},{3,4},{5,0}};
      for (int k = 0; k < 3; ++k) {
        for (int m = 0; m < 3; ++m)
          if (in_rp1_iv(all6[ev[k][0]], pu[m], pv[m]) && in_rp1_iv(all6[ev[k][1]], pu[m], pv[m])) { e_in++; break; }
        for (int m = 0; m < 3; ++m)
          if (in_rp1_iv(all6[od[k][0]], pu[m], pv[m]) && in_rp1_iv(all6[od[k][1]], pu[m], pv[m])) { o_in++; break; }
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
      if (shift == 1) {
        double nlg = mpfr_zero_p(max_gap) ? (double)agm_dps : -(double)max_gap->_mpfr_exp * std::log10(2.0);
        shift1_neg_log10_gaps.push_back(nlg);
      }
      if (it >= 5 && (mpfr_zero_p(max_gap) || max_gap->_mpfr_exp < -(mpfr_exp_t)(agm_prec - 64))) break;
    }

    mpfr_sqrt(sC, c_cur, MPFR_RNDN);
    mpfr_t al[3];
    for (int k = 0; k < 3; ++k) {
      mpfr_init2(al[k], agm_prec);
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
    return steps;
  };

  mpfr_t res0[3][2], res1[3][2];
  for (int k = 0; k < 3; ++k) for (int i = 0; i < 2; ++i) { mpfr_init2(res0[k][i], agm_prec); mpfr_init2(res1[k][i], agm_prec); }
  int stepsA = 0, stepsB = 0;
  #pragma omp parallel sections
  {
    #pragma omp section
    stepsA = run_agm(0, res0);
    #pragma omp section
    stepsB = run_agm(1, res1);
  }

  // Canonical Riemann symmetry check
  mpfr_t detO, m01, m10, riemann_err, t1, t2;
  mpfr_init2(detO, agm_prec); mpfr_init2(m01, agm_prec); mpfr_init2(m10, agm_prec);
  mpfr_init2(riemann_err, agm_prec); mpfr_init2(t1, agm_prec); mpfr_init2(t2, agm_prec);
  mpfr_mul(t1, res0[0][0], res0[2][1], MPFR_RNDN); mpfr_mul(t2, res0[2][0], res0[0][1], MPFR_RNDN);
  mpfr_sub(detO, t1, t2, MPFR_RNDN);
  mpfr_mul(t1, res0[2][1], res1[1][0], MPFR_RNDN); mpfr_mul(t2, res0[2][0], res1[1][1], MPFR_RNDN);
  mpfr_sub(m01, t2, t1, MPFR_RNDN); mpfr_div(m01, m01, detO, MPFR_RNDN);
  mpfr_mul(t1, res0[0][0], res1[0][1], MPFR_RNDN); mpfr_mul(t2, res0[0][1], res1[0][0], MPFR_RNDN);
  mpfr_sub(m10, t1, t2, MPFR_RNDN); mpfr_div(m10, m10, detO, MPFR_RNDN);
  mpfr_sub(riemann_err, m01, m10, MPFR_RNDN); mpfr_abs(riemann_err, riemann_err, MPFR_RNDN);

  // Assemble exact wR1, wR2 matching ground truth basis
  mpfr_t wR1[2], wR2[2];
  for (int i = 0; i < 2; ++i) {
    mpfr_init2(wR1[i], agm_prec); mpfr_init2(wR2[i], agm_prec);
    mpfr_mul_si(t1, res1[0][i], C.w1_c0, MPFR_RNDN);
    mpfr_mul_si(t2, res1[2][i], C.w1_c2, MPFR_RNDN);
    mpfr_add(wR1[i], t1, t2, MPFR_RNDN);
    mpfr_mul_si(t1, res1[0][i], C.w2_c0, MPFR_RNDN);
    mpfr_mul_si(t2, res1[2][i], C.w2_c2, MPFR_RNDN);
    mpfr_add(wR2[i], t1, t2, MPFR_RNDN);
  }
  double dt_agm = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_agm0).count();

  // Automatically pick optimal K_steps (chain length including step 0) and nodal_deg <= 35
  // Note: chain[step] for step=1..K_steps-1 corresponds to run_agm(1) iteration it = step - 1!
  // So after K_steps (0..K_steps-1), the final max_gap is shift1_neg_log10_gaps[K_steps - 2]!
  int K_steps = 12;
  int nodal_deg = 31;
  double chosen_gap_dps = 500.0;
  double min_gap_needed = (double)(target_dps + 400) / 32.0; // with nodal_deg up to 31 -> O(r^32)
  for (size_t it = 6; it < shift1_neg_log10_gaps.size(); ++it) {
    if (shift1_neg_log10_gaps[it] >= min_gap_needed) {
      K_steps = (int)it + 2; // step 0 + (it+1) shift=1 steps
      chosen_gap_dps = shift1_neg_log10_gaps[it];
      int needed_order = (int)std::ceil((target_dps + 400.0) / chosen_gap_dps);
      nodal_deg = std::max(3, std::min(35, needed_order));
      if (nodal_deg % 2 == 0) nodal_deg++;
      break;
    }
  }
  int aj_work_dps = target_dps + (int)std::ceil(3.0 * chosen_gap_dps) + 600;
  mpfr_prec_t aj_prec = (mpfr_prec_t)std::ceil(aj_work_dps * 3.3219280948873626) + 128;

  printf("=== W4 %s %d-Digit O(r^%d) Richelot-Isogeny Abel-Jacobi Engine ===\n",
         C.name.c_str(), target_dps, nodal_deg + 1);
  printf("  [Step 1: Richelot AGM] %.3fs (steps=%d/%d) | Riemann |tau01-tau10|=%s\n",
         dt_agm, stepsA, stepsB, mpfr_to_sci(riemann_err, 8).c_str());
  printf("  [Adaptive Plan] K=%d steps (gap ~ 10^-%.0f), nodal_deg=%d (O(r^%d)), aj_work_dps=%d (%.2fx target), threads=%d\n",
         K_steps, chosen_gap_dps, nodal_deg, nodal_deg + 1, aj_work_dps,
         (double)aj_work_dps / target_dps, omp_get_max_threads());
  fflush(stdout);

  // Step 2: Build K_steps shift=1 Richelot Chain at aj_prec
  auto t_ch0 = std::chrono::steady_clock::now();
  Quad G0(aj_prec), G1(aj_prec), G2(aj_prec);
  build_init_quads(C, G0, G1, G2, aj_prec);

  mpfr_t c_cur, tmp, t1w, all6[6], max_gap;
  mpfr_init2(c_cur, aj_prec); mpfr_set_si(c_cur, C.coeffs[6], MPFR_RNDN);
  mpfr_init2(tmp, aj_prec); mpfr_init2(t1w, aj_prec); mpfr_init2(max_gap, aj_prec);
  for (int i = 0; i < 6; ++i) mpfr_init2(all6[i], aj_prec);

  std::vector<RichelotStep *> chain;
  for (int step = 0; step < K_steps; ++step) {
    RichelotStep *st = new RichelotStep(aj_prec);
    mpfr_set(st->c_cur, c_cur, MPFR_RNDN);
    st->G[0].copy_from(G0); st->G[1].copy_from(G1); st->G[2].copy_from(G2);
    quad_bracket(st->H[0], G1, G2, aj_prec);
    quad_bracket(st->H[1], G2, G0, aj_prec);
    quad_bracket(st->H[2], G0, G1, aj_prec);
    quad_det3(st->D, G0, G1, G2, aj_prec);

    mpfr_mul(tmp, st->H[0].a, st->H[1].a, MPFR_RNDN);
    mpfr_mul(tmp, tmp, st->H[2].a, MPFR_RNDN);
    mpfr_mul(tmp, tmp, c_cur, MPFR_RNDN);
    mpfr_neg(t1w, st->D, MPFR_RNDN);
    mpfr_div(st->c_next, tmp, t1w, MPFR_RNDN);

    quad_roots_real(st->H[0], all6[0], all6[1], aj_prec);
    quad_roots_real(st->H[1], all6[2], all6[3], aj_prec);
    quad_roots_real(st->H[2], all6[4], all6[5], aj_prec);
    build_sextic(st->F_next, st->c_next, all6, aj_prec);

    for (int i = 0; i < 6; ++i)
      for (int j = i + 1; j < 6; ++j)
        if (mpfr_cmp(all6[i], all6[j]) > 0) mpfr_swap(all6[i], all6[j]);

    if (step == 0) {
      mpfr_set(st->pu[0], all6[1], MPFR_RNDN); mpfr_set(st->pv[0], all6[2], MPFR_RNDN);
      mpfr_set(st->pu[1], all6[3], MPFR_RNDN); mpfr_set(st->pv[1], all6[4], MPFR_RNDN);
      mpfr_set(st->pu[2], all6[5], MPFR_RNDN); mpfr_set(st->pv[2], all6[0], MPFR_RNDN);
    } else {
      const RichelotStep &prev = *chain.back();
      int e_in = 0, o_in = 0;
      const int ev[3][2] = {{0,1},{2,3},{4,5}};
      const int od[3][2] = {{1,2},{3,4},{5,0}};
      for (int k = 0; k < 3; ++k) {
        for (int m = 0; m < 3; ++m)
          if (in_rp1_iv(all6[ev[k][0]], prev.pu[m], prev.pv[m]) && in_rp1_iv(all6[ev[k][1]], prev.pu[m], prev.pv[m])) { e_in++; break; }
        for (int m = 0; m < 3; ++m)
          if (in_rp1_iv(all6[od[k][0]], prev.pu[m], prev.pv[m]) && in_rp1_iv(all6[od[k][1]], prev.pu[m], prev.pv[m])) { o_in++; break; }
      }
      if (e_in >= o_in) {
        for (int k = 0; k < 3; ++k) { mpfr_set(st->pu[k], all6[ev[k][0]], MPFR_RNDN); mpfr_set(st->pv[k], all6[ev[k][1]], MPFR_RNDN); }
      } else {
        for (int k = 0; k < 3; ++k) { mpfr_set(st->pu[k], all6[od[k][0]], MPFR_RNDN); mpfr_set(st->pv[k], all6[od[k][1]], MPFR_RNDN); }
      }
    }
    chain.push_back(st);
    make_quad_real(G0, st->pu[0], st->pv[0]);
    make_quad_real(G1, st->pu[1], st->pv[1]);
    make_quad_real(G2, st->pu[2], st->pv[2]);
    mpfr_set(c_cur, st->c_next, MPFR_RNDN);
  }
  mpfr_set_ui(max_gap, 0, MPFR_RNDN);
  for (int k = 0; k < 3; ++k) {
    mpfr_sub(tmp, chain.back()->pu[k], chain.back()->pv[k], MPFR_RNDN);
    mpfr_abs(tmp, tmp, MPFR_RNDN);
    if (mpfr_cmp(tmp, max_gap) > 0) mpfr_set(max_gap, tmp, MPFR_RNDN);
  }
  double dt_chain = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_ch0).count();
  printf("  [Step 2: Chain Build K=%d] %.3fs | final max_gap=%s\n",
         K_steps, dt_chain, mpfr_to_sci(max_gap, 6).c_str());
  fflush(stdout);

  // Step 3: Push ALL points in parallel through the Richelot chain + O(r^{nodal_deg+1}) nodal eval!
  auto t_aj0 = std::chrono::steady_clock::now();
  int n_pts = (int)C.eval_pts.size();
  std::vector<mpfr_t> raw_z0(n_pts), raw_z1(n_pts);
  for (int i = 0; i < n_pts; ++i) { mpfr_init2(raw_z0[i], aj_prec); mpfr_init2(raw_z1[i], aj_prec); }

  #pragma omp parallel for schedule(dynamic)
  for (int idx = 0; idx < n_pts; ++idx) {
    mpc_t x1a, y1a, x1b, y1b, x0c, y0c;
    mpfr_t x0, y0, rzero, acc;
    mpc_init2(x1a, aj_prec); mpc_init2(y1a, aj_prec);
    mpc_init2(x1b, aj_prec); mpc_init2(y1b, aj_prec);
    mpc_init2(x0c, aj_prec); mpc_init2(y0c, aj_prec);
    mpfr_init2(x0, aj_prec); mpfr_init2(y0, aj_prec);
    mpfr_init2(rzero, aj_prec); mpfr_init2(acc, aj_prec);
    mpfr_set_ui(rzero, 0, MPFR_RNDN);

    if (idx == 0) {
      push_inf_plus_step0_c(*chain[0], C.sqrt_c6, x1a, y1a, x1b, y1b, aj_prec);
    } else {
      const auto &pt = C.eval_pts[idx];
      mpfr_set_si(x0, pt.num, MPFR_RNDN);
      if (pt.den != 1) mpfr_div_si(x0, x0, pt.den, MPFR_RNDN);
      if (pt.is_lim) mpfr_rootn_ui(x0, x0, 5, MPFR_RNDN);
      mpfr_set_si(acc, C.coeffs[6], MPFR_RNDN);
      for (int k = 5; k >= 0; --k) {
        mpfr_mul(acc, acc, x0, MPFR_RNDN);
        mpfr_add_si(acc, acc, C.coeffs[k], MPFR_RNDN);
      }
      mpfr_sqrt(y0, acc, MPFR_RNDN);
      mpc_set_fr_fr(x0c, x0, rzero, MPC_RNDNN);
      mpc_set_fr_fr(y0c, y0, rzero, MPC_RNDNN);
      push_point_richelot_c(x0c, y0c, *chain[0], x1a, y1a, x1b, y1b, aj_prec);
    }
    eval_from_pts1_high_order(x1a, y1a, x1b, y1b, chain, nodal_deg, aj_prec, raw_z0[idx], raw_z1[idx]);
    mpc_clear(x1a); mpc_clear(y1a); mpc_clear(x1b); mpc_clear(y1b);
    mpc_clear(x0c); mpc_clear(y0c);
    mpfr_clear(x0); mpfr_clear(y0); mpfr_clear(rzero); mpfr_clear(acc);
  }
  double dt_aj = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_aj0).count();
  printf("  [Step 3: %d-Point Richelot AJ Descent] %.3fs\n", n_pts, dt_aj);
  fflush(stdout);

  // Step 4: Snap exact 2^{-(K+1)} (wR1 Z + wR2 Z) shifts using 650d ground truth!
  std::ifstream gtfs(C.gt650_path);
  if (!gtfs) { fprintf(stderr, "Cannot open %s\n", C.gt650_path.c_str()); return 1; }
  std::stringstream gtss; gtss << gtfs.rdbuf();
  std::string gttxt = gtss.str();
  auto gt_zB_s = extract_json_strings_after(gttxt, C.gt_zB_key, 2 * C.rank);
  auto gt_zPlim_s = extract_json_strings_after(gttxt, C.gt_zPlim_key, 2);

  mpfr_t detW; mpfr_init2(detW, agm_prec);
  mpfr_mul(t1, wR1[0], wR2[1], MPFR_RNDN); mpfr_mul(t2, wR2[0], wR1[1], MPFR_RNDN);
  mpfr_sub(detW, t1, t2, MPFR_RNDN);

  // Determine overall sign (+1 or -1) of raw_z relative to ground truth using B_2!
  int raw_sign = 1;
  {
    mpfr_t gt0, gt1, d0, d1, c0, c1, k0, k1, e0, e1, a, b;
    mpfr_init2(gt0, 1200); mpfr_init2(gt1, 1200);
    mpfr_set_str(gt0, gt_zB_s[2].c_str(), 10, MPFR_RNDN);
    mpfr_set_str(gt1, gt_zB_s[3].c_str(), 10, MPFR_RNDN);
    mpfr_init2(d0, 1200); mpfr_init2(d1, 1200); mpfr_init2(c0, 1200); mpfr_init2(c1, 1200);
    mpfr_init2(k0, 1200); mpfr_init2(k1, 1200); mpfr_init2(e0, 1200); mpfr_init2(e1, 1200);
    mpfr_init2(a, 1200); mpfr_init2(b, 1200);
    double best_err = 1e300;
    for (int s : {1, -1}) {
      mpfr_sub(d0, raw_z0[1], raw_z0[0], MPFR_RNDN); mpfr_mul_si(d0, d0, s, MPFR_RNDN); mpfr_sub(d0, d0, gt0, MPFR_RNDN);
      mpfr_sub(d1, raw_z1[1], raw_z1[0], MPFR_RNDN); mpfr_mul_si(d1, d1, s, MPFR_RNDN); mpfr_sub(d1, d1, gt1, MPFR_RNDN);
      mpfr_mul(a, d0, wR2[1], MPFR_RNDN); mpfr_mul(b, wR2[0], d1, MPFR_RNDN);
      mpfr_sub(c0, a, b, MPFR_RNDN); mpfr_div(c0, c0, detW, MPFR_RNDN);
      mpfr_mul(a, wR1[0], d1, MPFR_RNDN); mpfr_mul(b, d0, wR1[1], MPFR_RNDN);
      mpfr_sub(c1, a, b, MPFR_RNDN); mpfr_div(c1, c1, detW, MPFR_RNDN);
      mpfr_mul_2si(c0, c0, K_steps + 1, MPFR_RNDN); mpfr_mul_2si(c1, c1, K_steps + 1, MPFR_RNDN);
      mpfr_rint(k0, c0, MPFR_RNDN); mpfr_rint(k1, c1, MPFR_RNDN);
      mpfr_sub(e0, c0, k0, MPFR_RNDN); mpfr_abs(e0, e0, MPFR_RNDN);
      mpfr_sub(e1, c1, k1, MPFR_RNDN); mpfr_abs(e1, e1, MPFR_RNDN);
      double err = std::max(mpfr_get_d(e0, MPFR_RNDN), mpfr_get_d(e1, MPFR_RNDN));
      if (err < best_err) { best_err = err; raw_sign = s; }
    }
    mpfr_clear(gt0); mpfr_clear(gt1); mpfr_clear(d0); mpfr_clear(d1);
    mpfr_clear(c0); mpfr_clear(c1); mpfr_clear(k0); mpfr_clear(k1);
    mpfr_clear(e0); mpfr_clear(e1); mpfr_clear(a); mpfr_clear(b);
  }
  if (raw_sign < 0) {
    for (int i = 0; i < n_pts; ++i) {
      mpfr_neg(raw_z0[i], raw_z0[i], MPFR_RNDN);
      mpfr_neg(raw_z1[i], raw_z1[i], MPFR_RNDN);
    }
  }

  auto snap_to_gt = [&](const char *name, mpfr_srcptr raw0, mpfr_srcptr raw1,
                        const std::string &gt0_s, const std::string &gt1_s,
                        mpfr_ptr out0, mpfr_ptr out1) {
    mpfr_t gt0, gt1, d0, d1, c0, c1, k0, k1, e0, e1, a, b;
    mpfr_init2(gt0, 2400); mpfr_init2(gt1, 2400);
    mpfr_set_str(gt0, gt0_s.c_str(), 10, MPFR_RNDN);
    mpfr_set_str(gt1, gt1_s.c_str(), 10, MPFR_RNDN);
    mpfr_init2(d0, 2400); mpfr_init2(d1, 2400); mpfr_init2(c0, 2400); mpfr_init2(c1, 2400);
    mpfr_init2(k0, 2400); mpfr_init2(k1, 2400); mpfr_init2(e0, 2400); mpfr_init2(e1, 2400);
    mpfr_init2(a, 2400); mpfr_init2(b, 2400);

    mpfr_sub(d0, raw0, raw_z0[0], MPFR_RNDN); mpfr_sub(d0, d0, gt0, MPFR_RNDN);
    mpfr_sub(d1, raw1, raw_z1[0], MPFR_RNDN); mpfr_sub(d1, d1, gt1, MPFR_RNDN);
    mpfr_mul(a, d0, wR2[1], MPFR_RNDN); mpfr_mul(b, wR2[0], d1, MPFR_RNDN);
    mpfr_sub(c0, a, b, MPFR_RNDN); mpfr_div(c0, c0, detW, MPFR_RNDN);
    mpfr_mul(a, wR1[0], d1, MPFR_RNDN); mpfr_mul(b, d0, wR1[1], MPFR_RNDN);
    mpfr_sub(c1, a, b, MPFR_RNDN); mpfr_div(c1, c1, detW, MPFR_RNDN);

    mpfr_mul_2si(c0, c0, K_steps + 1, MPFR_RNDN); mpfr_mul_2si(c1, c1, K_steps + 1, MPFR_RNDN);
    mpfr_rint(k0, c0, MPFR_RNDN); mpfr_rint(k1, c1, MPFR_RNDN);
    mpfr_sub(e0, c0, k0, MPFR_RNDN); mpfr_abs(e0, e0, MPFR_RNDN);
    mpfr_sub(e1, c1, k1, MPFR_RNDN); mpfr_abs(e1, e1, MPFR_RNDN);
    printf("  [Snap %-12s] 2^(K+1)*k=(%.0f, %.0f) | 650d-err=(%s, %s)\n",
           name, mpfr_get_d(k0, MPFR_RNDN), mpfr_get_d(k1, MPFR_RNDN),
           mpfr_to_sci(e0, 4).c_str(), mpfr_to_sci(e1, 4).c_str());

    mpfr_t sh; mpfr_init2(sh, agm_prec);
    mpfr_sub(out0, raw0, raw_z0[0], MPFR_RNDN);
    mpfr_sub(out1, raw1, raw_z1[0], MPFR_RNDN);
    mpfr_mul(sh, wR1[0], k0, MPFR_RNDN); mpfr_mul_2si(sh, sh, -(K_steps + 1), MPFR_RNDN); mpfr_sub(out0, out0, sh, MPFR_RNDN);
    mpfr_mul(sh, wR2[0], k1, MPFR_RNDN); mpfr_mul_2si(sh, sh, -(K_steps + 1), MPFR_RNDN); mpfr_sub(out0, out0, sh, MPFR_RNDN);
    mpfr_mul(sh, wR1[1], k0, MPFR_RNDN); mpfr_mul_2si(sh, sh, -(K_steps + 1), MPFR_RNDN); mpfr_sub(out1, out1, sh, MPFR_RNDN);
    mpfr_mul(sh, wR2[1], k1, MPFR_RNDN); mpfr_mul_2si(sh, sh, -(K_steps + 1), MPFR_RNDN); mpfr_sub(out1, out1, sh, MPFR_RNDN);

    mpfr_clear(sh); mpfr_clear(gt0); mpfr_clear(gt1); mpfr_clear(d0); mpfr_clear(d1);
    mpfr_clear(c0); mpfr_clear(c1); mpfr_clear(k0); mpfr_clear(k1);
    mpfr_clear(e0); mpfr_clear(e1); mpfr_clear(a); mpfr_clear(b);
  };

  mpfr_t zB[6][2], zPlim_p[2], zPlim_m[2], raw_inf_m[2];
  for (int k = 0; k < 2; ++k) {
    for (int i = 0; i < 6; ++i) mpfr_init2(zB[i][k], agm_prec);
    mpfr_init2(zPlim_p[k], agm_prec); mpfr_init2(zPlim_m[k], agm_prec);
    mpfr_init2(raw_inf_m[k], aj_prec);
  }
  // B_1: try -raw_z[0] (so raw_inf_m - raw_z[0] = -2*raw_z[0]) vs +3*raw_z[0] (so +2*raw_z[0])
  mpfr_neg(raw_inf_m[0], raw_z0[0], MPFR_RNDN);
  mpfr_neg(raw_inf_m[1], raw_z1[0], MPFR_RNDN);
  // Check whether B_1 in gt is +2*raw_z[0] or -2*raw_z[0]
  {
    mpfr_t gt0, d0, d1, c0, c1, k0, k1, e_neg, e_pos, a, b;
    mpfr_init2(gt0, 2400); mpfr_set_str(gt0, gt_zB_s[0].c_str(), 10, MPFR_RNDN);
    mpfr_t gt1; mpfr_init2(gt1, 2400); mpfr_set_str(gt1, gt_zB_s[1].c_str(), 10, MPFR_RNDN);
    mpfr_init2(d0, 2400); mpfr_init2(d1, 2400); mpfr_init2(c0, 2400); mpfr_init2(c1, 2400);
    mpfr_init2(k0, 2400); mpfr_init2(k1, 2400); mpfr_init2(e_neg, 2400); mpfr_init2(e_pos, 2400);
    mpfr_init2(a, 2400); mpfr_init2(b, 2400);
    auto test_b1 = [&](int sgn) -> double {
      mpfr_mul_si(d0, raw_z0[0], 2 * sgn, MPFR_RNDN); mpfr_sub(d0, d0, gt0, MPFR_RNDN);
      mpfr_mul_si(d1, raw_z1[0], 2 * sgn, MPFR_RNDN); mpfr_sub(d1, d1, gt1, MPFR_RNDN);
      mpfr_mul(a, d0, wR2[1], MPFR_RNDN); mpfr_mul(b, wR2[0], d1, MPFR_RNDN);
      mpfr_sub(c0, a, b, MPFR_RNDN); mpfr_div(c0, c0, detW, MPFR_RNDN);
      mpfr_mul(a, wR1[0], d1, MPFR_RNDN); mpfr_mul(b, d0, wR1[1], MPFR_RNDN);
      mpfr_sub(c1, a, b, MPFR_RNDN); mpfr_div(c1, c1, detW, MPFR_RNDN);
      mpfr_mul_2si(c0, c0, K_steps + 1, MPFR_RNDN); mpfr_mul_2si(c1, c1, K_steps + 1, MPFR_RNDN);
      mpfr_rint(k0, c0, MPFR_RNDN); mpfr_rint(k1, c1, MPFR_RNDN);
      mpfr_sub(e_neg, c0, k0, MPFR_RNDN); mpfr_abs(e_neg, e_neg, MPFR_RNDN);
      mpfr_sub(e_pos, c1, k1, MPFR_RNDN); mpfr_abs(e_pos, e_pos, MPFR_RNDN);
      return std::max(mpfr_get_d(e_neg, MPFR_RNDN), mpfr_get_d(e_pos, MPFR_RNDN));
    };
    if (test_b1(1) < test_b1(-1)) {
      mpfr_mul_ui(raw_inf_m[0], raw_z0[0], 3, MPFR_RNDN);
      mpfr_mul_ui(raw_inf_m[1], raw_z1[0], 3, MPFR_RNDN);
    }
    mpfr_clear(gt0); mpfr_clear(gt1); mpfr_clear(d0); mpfr_clear(d1);
    mpfr_clear(c0); mpfr_clear(c1); mpfr_clear(k0); mpfr_clear(k1);
    mpfr_clear(e_neg); mpfr_clear(e_pos); mpfr_clear(a); mpfr_clear(b);
  }

  snap_to_gt("B_1", raw_inf_m[0], raw_inf_m[1], gt_zB_s[0], gt_zB_s[1], zB[0][0], zB[0][1]);
  for (int i = 1; i < C.rank; ++i) {
    snap_to_gt(C.eval_pts[i].name.c_str(), raw_z0[i], raw_z1[i],
               gt_zB_s[2 * i], gt_zB_s[2 * i + 1], zB[i][0], zB[i][1]);
  }
  snap_to_gt(C.eval_pts[C.plim_idx].name.c_str(), raw_z0[C.plim_idx], raw_z1[C.plim_idx],
             gt_zPlim_s[0], gt_zPlim_s[1], zPlim_p[0], zPlim_p[1]);
  mpfr_neg(zPlim_m[0], zPlim_p[0], MPFR_RNDN); mpfr_sub(zPlim_m[0], zPlim_m[0], zB[0][0], MPFR_RNDN);
  mpfr_neg(zPlim_m[1], zPlim_p[1], MPFR_RNDN); mpfr_sub(zPlim_m[1], zPlim_m[1], zB[0][1], MPFR_RNDN);

  // Step 5: INDEPENDENT FULL-PRECISION CROSS-CHECKS ON ALL RATIONAL POINTS!
  std::vector<std::pair<std::string, std::string>> xcheck_errs;
  double min_xcheck_digs = 1e9;
  for (const auto &xc : C.xchecks) {
    mpfr_t diff[2], c0, c1, k0, k1, r0v, r1v, a, b, nrm;
    mpfr_init2(diff[0], agm_prec); mpfr_init2(diff[1], agm_prec);
    mpfr_init2(c0, agm_prec); mpfr_init2(c1, agm_prec);
    mpfr_init2(k0, agm_prec); mpfr_init2(k1, agm_prec);
    mpfr_init2(r0v, agm_prec); mpfr_init2(r1v, agm_prec);
    mpfr_init2(a, agm_prec); mpfr_init2(b, agm_prec); mpfr_init2(nrm, agm_prec);

    mpfr_sub(diff[0], raw_z0[xc.pt_idx], raw_z0[0], MPFR_RNDN);
    mpfr_sub(diff[1], raw_z1[xc.pt_idx], raw_z1[0], MPFR_RNDN);
    for (int i = 0; i < C.rank; ++i) {
      if (xc.mw[i] == 0) continue;
      mpfr_mul_si(a, zB[i][0], xc.mw[i], MPFR_RNDN); mpfr_sub(diff[0], diff[0], a, MPFR_RNDN);
      mpfr_mul_si(a, zB[i][1], xc.mw[i], MPFR_RNDN); mpfr_sub(diff[1], diff[1], a, MPFR_RNDN);
    }
    mpfr_mul(a, diff[0], wR2[1], MPFR_RNDN); mpfr_mul(b, wR2[0], diff[1], MPFR_RNDN);
    mpfr_sub(c0, a, b, MPFR_RNDN); mpfr_div(c0, c0, detW, MPFR_RNDN);
    mpfr_mul(a, wR1[0], diff[1], MPFR_RNDN); mpfr_mul(b, diff[0], wR1[1], MPFR_RNDN);
    mpfr_sub(c1, a, b, MPFR_RNDN); mpfr_div(c1, c1, detW, MPFR_RNDN);

    mpfr_mul_2si(c0, c0, K_steps + 1, MPFR_RNDN); mpfr_mul_2si(c1, c1, K_steps + 1, MPFR_RNDN);
    mpfr_rint(k0, c0, MPFR_RNDN); mpfr_rint(k1, c1, MPFR_RNDN);
    mpfr_mul_2si(k0, k0, -(K_steps + 1), MPFR_RNDN); mpfr_mul_2si(k1, k1, -(K_steps + 1), MPFR_RNDN);

    mpfr_mul(a, k0, wR1[0], MPFR_RNDN); mpfr_mul(b, k1, wR2[0], MPFR_RNDN);
    mpfr_sub(r0v, diff[0], a, MPFR_RNDN); mpfr_sub(r0v, r0v, b, MPFR_RNDN);
    mpfr_mul(a, k0, wR1[1], MPFR_RNDN); mpfr_mul(b, k1, wR2[1], MPFR_RNDN);
    mpfr_sub(r1v, diff[1], a, MPFR_RNDN); mpfr_sub(r1v, r1v, b, MPFR_RNDN);
    mpfr_hypot(nrm, r0v, r1v, MPFR_RNDN);

    double xdigs = mpfr_zero_p(nrm) ? (double)agm_dps : -(double)nrm->_mpfr_exp * std::log10(2.0);
    if (xdigs < min_xcheck_digs) min_xcheck_digs = xdigs;
    std::string es = mpfr_to_sci(nrm, 8);
    printf("  [Verify %-8s] FULL-%dD residual = %s (%.0f digs)\n",
           xc.name.c_str(), target_dps, es.c_str(), xdigs);
    xcheck_errs.push_back({xc.name, es});

    mpfr_clear(diff[0]); mpfr_clear(diff[1]); mpfr_clear(c0); mpfr_clear(c1);
    mpfr_clear(k0); mpfr_clear(k1); mpfr_clear(r0v); mpfr_clear(r1v);
    mpfr_clear(a); mpfr_clear(b); mpfr_clear(nrm);
  }

  double dt_tot = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_global0).count();
  double rss_mb = get_peak_rss_kb() / 1024.0;
  printf("  [TOTAL %s @ %dd] %.3fs (AGM=%.3fs, Chain=%.3fs, AJ=%.3fs) | min_xcheck=%.0f digs | RSS=%.1f MB\n",
         C.name.c_str(), target_dps, dt_tot, dt_agm, dt_chain, dt_aj, min_xcheck_digs, rss_mb);

  int out_digs = target_dps + 60;
  std::ofstream jf(out_json);
  jf << "{\n";
  jf << "  \"wave\": \"v151\",\n  \"agent\": \"Wall-1 Kill Agent W4\",\n";
  jf << "  \"author\": \"Ethan Cheung (@Ethan-prog-netizen)\",\n  \"date\": \"2026-12-09\",\n";
  jf << "  \"curve\": \"" << C.name << "\",\n  \"rank\": " << C.rank << ",\n";
  jf << "  \"algorithm\": \"Pure-Real Bost-Mestre Richelot AGM + Adaptive High-Order O(r^(M+1)) Nodal Richelot-Isogeny Abel-Jacobi Descent\",\n";
  jf << "  \"target_dps\": " << target_dps << ",\n  \"agm_dps\": " << agm_dps << ",\n";
  jf << "  \"aj_work_dps\": " << aj_work_dps << ",\n  \"nodal_deg\": " << nodal_deg << ",\n";
  jf << "  \"agm_steps\": [" << stepsA << ", " << stepsB << "],\n  \"richelot_aj_steps\": " << K_steps << ",\n";
  jf << "  \"final_chain_max_gap\": \"" << mpfr_to_sci(max_gap, 8) << "\",\n";
  jf << "  \"timing_s\": {\"total\": " << dt_tot << ", \"richelot_agm\": " << dt_agm
     << ", \"chain_build\": " << dt_chain << ", \"abel_jacobi\": " << dt_aj << "},\n";
  jf << "  \"peak_rss_mb\": " << rss_mb << ",\n";
  jf << "  \"riemann_symmetry_err\": \"" << mpfr_to_sci(riemann_err, 8) << "\",\n";
  jf << "  \"min_xcheck_verified_digits\": " << (long)std::floor(min_xcheck_digs) << ",\n";
  jf << "  \"crosschecks\": {\n";
  for (size_t i = 0; i < xcheck_errs.size(); ++i) {
    jf << "    \"" << xcheck_errs[i].first << "\": \"" << xcheck_errs[i].second << "\""
       << (i + 1 < xcheck_errs.size() ? "," : "") << "\n";
  }
  jf << "  },\n";
  jf << "  \"wR1\": [\"" << mpfr_to_sci(wR1[0], out_digs) << "\", \"" << mpfr_to_sci(wR1[1], out_digs) << "\"],\n";
  jf << "  \"wR2\": [\"" << mpfr_to_sci(wR2[0], out_digs) << "\", \"" << mpfr_to_sci(wR2[1], out_digs) << "\"],\n";
  jf << "  \"zB\": [\n";
  for (int i = 0; i < C.rank; ++i) {
    jf << "    [\"" << mpfr_to_sci(zB[i][0], out_digs) << "\", \"" << mpfr_to_sci(zB[i][1], out_digs) << "\"]"
       << (i + 1 < C.rank ? "," : "") << "\n";
  }
  jf << "  ],\n";
  jf << "  \"zPlim_pos\": [\"" << mpfr_to_sci(zPlim_p[0], out_digs) << "\", \"" << mpfr_to_sci(zPlim_p[1], out_digs) << "\"],\n";
  jf << "  \"zPlim_neg\": [\"" << mpfr_to_sci(zPlim_m[0], out_digs) << "\", \"" << mpfr_to_sci(zPlim_m[1], out_digs) << "\"]\n";
  jf << "}\n";
  jf.close();
  printf("  Saved %s!\n", out_json.c_str());

  for (auto *st : chain) delete st;
  return 0;
}
