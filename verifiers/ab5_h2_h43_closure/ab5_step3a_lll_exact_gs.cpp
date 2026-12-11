// MISSION AB5 — Step 3A:
// Progressive-Precision 6D GMP/MPFR Inhomogeneous LLL +
// 100% EXACT RATIONAL GRAM-SCHMIDT CERTIFICATION (ZERO FLOATING-POINT LLL ASSUMPTIONS!)
// + Live Exhaustive Small-Box Scan over [-B_BOX, B_BOX]^4
// Runs BOTH sheets (P_lim^- and P_lim^+) sharing Stage 1 B_red/U_tot/D_k!
//
// Standalone C++17 certifier with ZERO hardcoded workspace paths.

#include "mpfr_abi.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

extern "C" {
void __gmpz_divexact(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_tdiv_q(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_tdiv_r(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_sqrt(mpz_ptr, mpz_srcptr);
int  __gmpz_cmp(mpz_srcptr, mpz_srcptr);
void __gmpz_mul_ui(mpz_ptr, mpz_srcptr, unsigned long);
void __gmpz_add_ui(mpz_ptr, mpz_srcptr, unsigned long);
void __gmpz_sub_ui(mpz_ptr, mpz_srcptr, unsigned long);
}

static inline int mpz_sgn_inline(mpz_srcptr x) { return x->_mp_size < 0 ? -1 : (x->_mp_size > 0 ? 1 : 0); }

static std::string mpz_to_str(mpz_srcptr x) {
  char *buf = __gmpz_get_str(nullptr, 10, x);
  std::string s(buf);
  std::free(buf);
  return s;
}

static double mpz_log10(mpz_srcptr x) {
  if (mpz_sgn_inline(x) == 0) return -1e300;
  mpfr_t f; mpfr_init2(f, 128);
  mpfr_set_z(f, x, MPFR_RNDN);
  mpfr_abs(f, f, MPFR_RNDN);
  mpfr_log10(f, f, MPFR_RNDN);
  double v = mpfr_get_d(f, MPFR_RNDN);
  mpfr_clear(f);
  return v;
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

struct Mat6Z {
  mpz_t a[6][6];
  Mat6Z() { for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) __gmpz_init(a[i][j]); }
  ~Mat6Z() { for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) __gmpz_clear(a[i][j]); }
  void set_identity() {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) __gmpz_set_si(a[i][j], (i == j) ? 1 : 0);
  }
  void copy_from(const Mat6Z &o) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) __gmpz_set(a[i][j], o.a[i][j]);
  }
};

static size_t max_bits_mat(const Mat6Z &M) {
  size_t mx = 0;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      size_t b = __gmpz_sizeinbase(M.a[i][j], 2);
      if (b > mx) mx = b;
    }
  return mx;
}

static void mat6z_mul(Mat6Z &out, const Mat6Z &A, const Mat6Z &B) {
  Mat6Z R;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      __gmpz_set_si(R.a[i][j], 0);
      for (int k = 0; k < 6; ++k)
        if (A.a[i][k]->_mp_size != 0 && B.a[k][j]->_mp_size != 0)
          __gmpz_addmul(R.a[i][j], A.a[i][k], B.a[k][j]);
    }
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) __gmpz_swap(out.a[i][j], R.a[i][j]);
}

static bool mat6z_equal(const Mat6Z &A, const Mat6Z &B) {
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j)
      if (__gmpz_cmp(A.a[i][j], B.a[i][j]) != 0) return false;
  return true;
}

static void bareiss_det_nxn(mpz_ptr det_out, const Mat6Z &M_in, int n) {
  mpz_t A[6][6], prev, t1, t2;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) __gmpz_init_set(A[i][j], M_in.a[i][j]);
  __gmpz_init_set_si(prev, 1);
  __gmpz_init(t1); __gmpz_init(t2);
  int sign = 1;

  for (int k = 0; k < n - 1; ++k) {
    if (mpz_sgn_inline(A[k][k]) == 0) {
      int piv = -1;
      for (int r = k + 1; r < n; ++r) {
        if (mpz_sgn_inline(A[r][k]) != 0) { piv = r; break; }
      }
      if (piv < 0) { __gmpz_set_si(det_out, 0); goto cleanup; }
      for (int c = k; c < n; ++c) __gmpz_swap(A[k][c], A[piv][c]);
      sign = -sign;
    }
    for (int i = k + 1; i < n; ++i) {
      for (int j = k + 1; j < n; ++j) {
        __gmpz_mul(t1, A[k][k], A[i][j]);
        __gmpz_mul(t2, A[i][k], A[k][j]);
        __gmpz_sub(t1, t1, t2);
        __gmpz_divexact(A[i][j], t1, prev);
      }
    }
    __gmpz_set(prev, A[k][k]);
  }
  __gmpz_set(det_out, A[n - 1][n - 1]);
  if (sign < 0) __gmpz_neg(det_out, det_out);

cleanup:
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) __gmpz_clear(A[i][j]);
  __gmpz_clear(prev); __gmpz_clear(t1); __gmpz_clear(t2);
}

static int lll_6d_chunked_with_U(Mat6Z &B, Mat6Z &U_tot, double delta = 0.99) {
  U_tot.set_identity();
  const mpfr_prec_t WPREC = 1024;
  mpfr_t bf[6][6], bstar[6][6], mu[6][6], Bnorm[6], tmp, tmp2, q_fr, d_fr;
  for (int i = 0; i < 6; ++i) {
    mpfr_init2(Bnorm[i], WPREC);
    for (int j = 0; j < 6; ++j) {
      mpfr_init2(bf[i][j], WPREC); mpfr_init2(bstar[i][j], WPREC); mpfr_init2(mu[i][j], WPREC);
    }
  }
  mpfr_init2(tmp, WPREC); mpfr_init2(tmp2, WPREC);
  mpfr_init2(q_fr, WPREC); mpfr_init2(d_fr, WPREC);
  mpfr_set_d(d_fr, delta, MPFR_RNDN);
  mpz_t q_z; __gmpz_init(q_z);
  int total_swaps = 0;

  for (int outer = 0; outer < 10000; ++outer) {
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) mpfr_set_z(bf[i][j], B.a[i][j], MPFR_RNDN);
    Mat6Z U; U.set_identity();

    auto recompute_gs = [&](int from_k) {
      for (int k = from_k; k < 6; ++k) {
        for (int i = 0; i < 6; ++i) mpfr_set(bstar[i][k], bf[i][k], MPFR_RNDN);
        for (int j = 0; j < k; ++j) {
          mpfr_set_ui(tmp, 0, MPFR_RNDN);
          for (int i = 0; i < 6; ++i) {
            mpfr_mul(tmp2, bf[i][k], bstar[i][j], MPFR_RNDN);
            mpfr_add(tmp, tmp, tmp2, MPFR_RNDN);
          }
          if (mpfr_zero_p(Bnorm[j])) mpfr_set_ui(mu[k][j], 0, MPFR_RNDN);
          else mpfr_div(mu[k][j], tmp, Bnorm[j], MPFR_RNDN);
          for (int i = 0; i < 6; ++i) {
            mpfr_mul(tmp2, mu[k][j], bstar[i][j], MPFR_RNDN);
            mpfr_sub(bstar[i][k], bstar[i][k], tmp2, MPFR_RNDN);
          }
        }
        mpfr_set_ui(Bnorm[k], 0, MPFR_RNDN);
        for (int i = 0; i < 6; ++i) {
          mpfr_sqr(tmp2, bstar[i][k], MPFR_RNDN);
          mpfr_add(Bnorm[k], Bnorm[k], tmp2, MPFR_RNDN);
        }
      }
    };

    recompute_gs(0);
    int k = 1, inner_swaps = 0;
    bool changed = false, overflow_guard = false;
    while (k < 6) {
      for (int j = k - 1; j >= 0; --j) {
        mpfr_abs(tmp, mu[k][j], MPFR_RNDN);
        if (mpfr_cmp_d(tmp, 0.5) > 0) {
          mpfr_rint(q_fr, mu[k][j], MPFR_RNDN);
          if (!mpfr_zero_p(q_fr) && q_fr->_mpfr_exp > 400) {
            mpfr_get_z(q_z, q_fr, MPFR_RNDN);
            for (int r = 0; r < 6; ++r) __gmpz_submul(U.a[r][k], U.a[r][j], q_z);
            changed = true; overflow_guard = true; break;
          }
          mpfr_get_z(q_z, q_fr, MPFR_RNDN);
          if (q_z->_mp_size != 0) {
            changed = true;
            for (int r = 0; r < 6; ++r) {
              __gmpz_submul(U.a[r][k], U.a[r][j], q_z);
              mpfr_mul(tmp2, q_fr, bf[r][j], MPFR_RNDN);
              mpfr_sub(bf[r][k], bf[r][k], tmp2, MPFR_RNDN);
            }
            for (int r = 0; r < j; ++r) {
              mpfr_mul(tmp2, q_fr, mu[j][r], MPFR_RNDN);
              mpfr_sub(mu[k][r], mu[k][r], tmp2, MPFR_RNDN);
            }
            mpfr_sub(mu[k][j], mu[k][j], q_fr, MPFR_RNDN);
          }
        }
      }
      if (overflow_guard || max_bits_mat(U) > 400) { overflow_guard = true; break; }
      mpfr_sqr(tmp, mu[k][k - 1], MPFR_RNDN);
      mpfr_sub(tmp, d_fr, tmp, MPFR_RNDN);
      mpfr_mul(tmp, tmp, Bnorm[k - 1], MPFR_RNDN);
      if (mpfr_cmp(Bnorm[k], tmp) >= 0) {
        k++;
      } else {
        for (int r = 0; r < 6; ++r) {
          mpfr_swap(bf[r][k], bf[r][k - 1]);
          __gmpz_swap(U.a[r][k], U.a[r][k - 1]);
        }
        changed = true; inner_swaps++; total_swaps++;
        recompute_gs(k - 1);
        k = std::max(k - 1, 1);
        if (inner_swaps > 200) break;
      }
    }
    if (changed) { mat6z_mul(B, B, U); mat6z_mul(U_tot, U_tot, U); }
    else break;
  }

  __gmpz_clear(q_z);
  mpfr_clear(tmp); mpfr_clear(tmp2); mpfr_clear(q_fr); mpfr_clear(d_fr);
  for (int i = 0; i < 6; ++i) {
    mpfr_clear(Bnorm[i]);
    for (int j = 0; j < 6; ++j) { mpfr_clear(bf[i][j]); mpfr_clear(bstar[i][j]); mpfr_clear(mu[i][j]); }
  }
  return total_swaps;
}

struct ExactStageCert {
  int stage_id, C_exp, swaps, det_U;
  double log10_M_in, log10_M_out, time_lll_s, time_cert_s;
  int64_t M_out_int;
  bool exact_basis_membership, exact_gram_det_identity, exact_all_D_positive, exact_inequality_certified;
  double log10_bstar_norms[6], log10_L_inhom, log10_S_round, log10_L_lower, dist_alpha6;
  std::string Delta_str, rmin_str, Qlow_str;
};

struct NearHit {
  int n[4];
  double d_l2, d_inf;
};

struct SharedLatticeReduction {
  Mat6Z B_orig, B_red, U_tot;
  mpz_t D[7], Delta;
  bool exact_basis_membership, exact_gram_det_identity, exact_all_D_positive;
  int det_U, swaps;
  double time_lll_s, time_base_cert_s;
  double log10_bstar_norms[6];
  SharedLatticeReduction() {
    for (int k = 0; k <= 6; ++k) __gmpz_init(D[k]);
    __gmpz_init(Delta);
  }
  ~SharedLatticeReduction() {
    for (int k = 0; k <= 6; ++k) __gmpz_clear(D[k]);
    __gmpz_clear(Delta);
  }
};

static void build_and_reduce_lattice(
    int C_exp, const mpfr_t zB[4][2], const mpfr_t wT[2][2], mpfr_prec_t PREC,
    SharedLatticeReduction &S) {
  mpz_t C_z; __gmpz_init(C_z); __gmpz_ui_pow_ui(C_z, 10, (unsigned long)C_exp);
  mpfr_t C_fr, prod, rnd;
  mpfr_init2(C_fr, PREC); mpfr_init2(prod, PREC); mpfr_init2(rnd, PREC);
  mpfr_set_z(C_fr, C_z, MPFR_RNDN);

  for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) __gmpz_set_si(S.B_orig.a[i][j], 0);
  for (int i = 0; i < 4; ++i) {
    __gmpz_set_si(S.B_orig.a[i][i], 1);
    for (int k = 0; k < 2; ++k) {
      mpfr_mul(prod, C_fr, zB[i][k], MPFR_RNDN); mpfr_rint(rnd, prod, MPFR_RNDN);
      mpfr_get_z(S.B_orig.a[4 + k][i], rnd, MPFR_RNDN);
    }
  }
  for (int j = 0; j < 2; ++j)
    for (int k = 0; k < 2; ++k) {
      mpfr_mul(prod, C_fr, wT[j][k], MPFR_RNDN); mpfr_rint(rnd, prod, MPFR_RNDN);
      mpfr_get_z(S.B_orig.a[4 + k][4 + j], rnd, MPFR_RNDN);
    }

  auto t0 = std::chrono::steady_clock::now();
  S.U_tot.set_identity();
  S.swaps = 0;
  if (C_exp <= 100) {
    S.B_red.copy_from(S.B_orig);
    S.swaps = lll_6d_chunked_with_U(S.B_red, S.U_tot, 0.99);
  } else {
    const int STEP = 100;
    for (int p_cur = STEP; p_cur <= C_exp; p_cur = (p_cur == C_exp) ? C_exp + 1 : std::min(p_cur + STEP, C_exp)) {
      Mat6Z B_step, U_step;
      mpz_t Cs_z; __gmpz_init(Cs_z); __gmpz_ui_pow_ui(Cs_z, 10, (unsigned long)p_cur);
      mpfr_t Cs_fr; mpfr_init2(Cs_fr, PREC); mpfr_set_z(Cs_fr, Cs_z, MPFR_RNDN);
      for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) __gmpz_set_si(B_step.a[i][j], 0);
      for (int i = 0; i < 4; ++i) {
        __gmpz_set_si(B_step.a[i][i], 1);
        for (int k = 0; k < 2; ++k) {
          mpfr_mul(prod, Cs_fr, zB[i][k], MPFR_RNDN); mpfr_rint(rnd, prod, MPFR_RNDN);
          mpfr_get_z(B_step.a[4 + k][i], rnd, MPFR_RNDN);
        }
      }
      for (int j = 0; j < 2; ++j)
        for (int k = 0; k < 2; ++k) {
          mpfr_mul(prod, Cs_fr, wT[j][k], MPFR_RNDN); mpfr_rint(rnd, prod, MPFR_RNDN);
          mpfr_get_z(B_step.a[4 + k][4 + j], rnd, MPFR_RNDN);
        }
      __gmpz_clear(Cs_z); mpfr_clear(Cs_fr);
      mat6z_mul(B_step, B_step, S.U_tot);
      S.swaps += lll_6d_chunked_with_U(B_step, U_step, 0.99);
      mat6z_mul(S.U_tot, S.U_tot, U_step);
      if (p_cur % 5000 == 0 || p_cur == C_exp) { printf("    [LLL prog] p_cur=%d/%d swaps=%d t=%.1fs\n", p_cur, C_exp, S.swaps, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); fflush(stdout); }
      if (p_cur == C_exp) S.B_red.copy_from(B_step);
    }
  }
  S.time_lll_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

  auto tc0 = std::chrono::steady_clock::now();
  Mat6Z B_chk; mat6z_mul(B_chk, S.B_orig, S.U_tot);
  S.exact_basis_membership = mat6z_equal(B_chk, S.B_red);

  mpz_t detU, abs_detU; __gmpz_init(detU); __gmpz_init(abs_detU);
  bareiss_det_nxn(detU, S.U_tot, 6);
  __gmpz_abs(abs_detU, detU);
  S.det_U = (__gmpz_cmp_ui(abs_detU, 1) == 0) ? mpz_sgn_inline(detU) : 0;

  Mat6Z G;
  for (int i = 0; i < 6; ++i)
    for (int j = 0; j < 6; ++j) {
      __gmpz_set_si(G.a[i][j], 0);
      for (int r = 0; r < 6; ++r) __gmpz_addmul(G.a[i][j], S.B_red.a[r][i], S.B_red.a[r][j]);
    }
  __gmpz_set_si(S.D[0], 1);
  S.exact_all_D_positive = true;
  for (int k = 1; k <= 6; ++k) {
    bareiss_det_nxn(S.D[k], G, k);
    if (mpz_sgn_inline(S.D[k]) <= 0) S.exact_all_D_positive = false;
    S.log10_bstar_norms[k - 1] = 0.5 * (mpz_log10(S.D[k]) - mpz_log10(S.D[k - 1]));
  }
  bareiss_det_nxn(S.Delta, S.B_red, 6);
  mpz_t Delta2; __gmpz_init(Delta2); __gmpz_mul(Delta2, S.Delta, S.Delta);
  S.exact_gram_det_identity = (__gmpz_cmp(S.D[6], Delta2) == 0);
  S.time_base_cert_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count();

  __gmpz_clear(C_z); __gmpz_clear(detU); __gmpz_clear(abs_detU); __gmpz_clear(Delta2);
  mpfr_clear(C_fr); mpfr_clear(prod); mpfr_clear(rnd);
}

static ExactStageCert certify_target_on_lattice(
    int stage_id, int C_exp, const SharedLatticeReduction &S,
    const mpfr_t zP[2], mpz_srcptr M_cur, mpfr_prec_t PREC,
    long cm_ceil, long c0_ceil, double K_L2, double C_h, double LAMBDA_MIN, bool save_exact) {
  auto tc0 = std::chrono::steady_clock::now();
  ExactStageCert cert;
  cert.stage_id = stage_id; cert.C_exp = C_exp;
  cert.swaps = S.swaps; cert.det_U = S.det_U;
  cert.time_lll_s = S.time_lll_s;
  cert.exact_basis_membership = S.exact_basis_membership;
  cert.exact_gram_det_identity = S.exact_gram_det_identity;
  cert.exact_all_D_positive = S.exact_all_D_positive;
  for (int k = 0; k < 6; ++k) cert.log10_bstar_norms[k] = S.log10_bstar_norms[k];
  cert.log10_M_in = mpz_log10(M_cur);

  mpz_t C_z, y_vec[6];
  __gmpz_init(C_z); __gmpz_ui_pow_ui(C_z, 10, (unsigned long)C_exp);
  for (int i = 0; i < 6; ++i) __gmpz_init(y_vec[i]);
  mpfr_t C_fr, prod, rnd;
  mpfr_init2(C_fr, PREC); mpfr_init2(prod, PREC); mpfr_init2(rnd, PREC);
  mpfr_set_z(C_fr, C_z, MPFR_RNDN);
  for (int i = 0; i < 4; ++i) __gmpz_set_si(y_vec[i], 0);
  for (int k = 0; k < 2; ++k) {
    mpfr_mul(prod, C_fr, zP[k], MPFR_RNDN); mpfr_rint(rnd, prod, MPFR_RNDN);
    mpfr_get_z(y_vec[4 + k], rnd, MPFR_RNDN);
  }

  Mat6Z By; By.copy_from(S.B_red);
  for (int r = 0; r < 6; ++r) __gmpz_set(By.a[r][5], y_vec[r]);
  mpz_t N6, absD, rem, rem2, rmin;
  __gmpz_init(N6); __gmpz_init(absD); __gmpz_init(rem); __gmpz_init(rem2); __gmpz_init(rmin);
  bareiss_det_nxn(N6, By, 6);
  __gmpz_abs(absD, S.Delta);
  __gmpz_abs(rem, N6);
  __gmpz_tdiv_r(rem, rem, absD);
  __gmpz_sub(rem2, absD, rem);
  if (__gmpz_cmp(rem, rem2) <= 0) __gmpz_set(rmin, rem); else __gmpz_set(rmin, rem2);

  {
    mpfr_t rf, df; mpfr_init2(rf, 128); mpfr_init2(df, 128);
    mpfr_set_z(rf, rmin, MPFR_RNDN); mpfr_set_z(df, absD, MPFR_RNDN);
    mpfr_div(rf, rf, df, MPFR_RNDN);
    cert.dist_alpha6 = mpfr_get_d(rf, MPFR_RNDN);
    mpfr_clear(rf); mpfr_clear(df);
  }

  mpz_t S_round, fourM2, rmin2, quot, rad_sq, rad_int, twoS, Q_low, rhs, lhs_chk, two_z;
  __gmpz_init(S_round); __gmpz_init(fourM2); __gmpz_init(rmin2);
  __gmpz_init(quot); __gmpz_init(rad_sq); __gmpz_init(rad_int);
  __gmpz_init(twoS); __gmpz_init(Q_low); __gmpz_init(rhs); __gmpz_init(lhs_chk);
  __gmpz_init_set_si(two_z, 2);

  __gmpz_mul_ui(S_round, M_cur, (unsigned long)(4 + cm_ceil));
  __gmpz_add_ui(S_round, S_round, (unsigned long)(c0_ceil + 2));
  __gmpz_tdiv_q(S_round, S_round, two_z);
  __gmpz_add_ui(S_round, S_round, 2);

  __gmpz_mul(fourM2, M_cur, M_cur); __gmpz_mul_ui(fourM2, fourM2, 4);
  __gmpz_mul(rmin2, rmin, rmin);
  __gmpz_tdiv_q(quot, rmin2, S.D[5]);
  __gmpz_sub(rad_sq, quot, fourM2);

  cert.exact_inequality_certified = false;
  if (mpz_sgn_inline(rad_sq) > 0) {
    __gmpz_sqrt(rad_int, rad_sq);
    __gmpz_mul_ui(twoS, S_round, 2);
    if (__gmpz_cmp(rad_int, twoS) > 0) {
      __gmpz_sub(Q_low, rad_int, twoS);
      if (__gmpz_cmp_ui(Q_low, 1) > 0) __gmpz_sub_ui(Q_low, Q_low, 1);
      __gmpz_add(lhs_chk, Q_low, twoS);
      __gmpz_mul(lhs_chk, lhs_chk, lhs_chk);
      __gmpz_add(lhs_chk, lhs_chk, fourM2);
      __gmpz_mul(rhs, S.D[5], lhs_chk);
      if (__gmpz_cmp(rmin2, rhs) > 0) cert.exact_inequality_certified = true;
    }
  }
  cert.time_cert_s = S.time_base_cert_s + std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count();
  cert.log10_L_inhom = mpz_log10(rmin) - 0.5 * mpz_log10(S.D[5]);
  cert.log10_S_round = mpz_log10(S_round);
  cert.log10_L_lower = mpz_log10(Q_low) - (double)C_exp;

  if (!cert.exact_basis_membership || std::abs(cert.det_U) != 1 ||
      !cert.exact_gram_det_identity || !cert.exact_all_D_positive ||
      !cert.exact_inequality_certified) {
    fprintf(stderr, "FATAL: Exact cert FAILED Stage %d!\n", stage_id);
    std::exit(1);
  }

  double ln_L_lower = cert.log10_L_lower * std::log(10.0);
  double h_max = 1.5 * (std::log(K_L2) - ln_L_lower) + C_h;
  double M_next_d = std::sqrt(h_max / LAMBDA_MIN);
  cert.M_out_int = (int64_t)std::floor(M_next_d);
  cert.log10_M_out = std::log10(M_next_d);

  if (save_exact) {
    cert.Delta_str = mpz_to_str(S.Delta);
    cert.rmin_str = mpz_to_str(rmin);
    cert.Qlow_str = mpz_to_str(Q_low);
  }

  __gmpz_clear(C_z); for (int i = 0; i < 6; ++i) __gmpz_clear(y_vec[i]);
  mpfr_clear(C_fr); mpfr_clear(prod); mpfr_clear(rnd);
  __gmpz_clear(N6); __gmpz_clear(absD); __gmpz_clear(rem); __gmpz_clear(rem2); __gmpz_clear(rmin);
  __gmpz_clear(S_round); __gmpz_clear(fourM2); __gmpz_clear(rmin2);
  __gmpz_clear(quot); __gmpz_clear(rad_sq); __gmpz_clear(rad_int);
  __gmpz_clear(twoS); __gmpz_clear(Q_low); __gmpz_clear(rhs); __gmpz_clear(lhs_chk); __gmpz_clear(two_z);
  return cert;
}

int main(int argc, char **argv) {
  setvbuf(stdout, nullptr, _IONBF, 0);
  std::string curve = "h2";
  std::string aj_json = "ab5_h2_aj_28000d.json";
  std::string out_json = "ab5_h2_lll_cert.json";

  for (int i = 1; i < argc; ++i) {
    if (std::string(argv[i]) == "--curve" && i + 1 < argc) curve = argv[++i];
    else if (std::string(argv[i]) == "--aj" && i + 1 < argc) aj_json = argv[++i];
    else if (std::string(argv[i]) == "--out" && i + 1 < argc) out_json = argv[++i];
  }

  double K_L2, C_h, LAMBDA_MIN, V_STAR;
  if (curve == "h2") { K_L2 = 0.175685; C_h = 11.305; LAMBDA_MIN = 0.06531000; V_STAR = 30.0; }
  else if (curve == "h43") { K_L2 = 0.077448; C_h = 15.305; LAMBDA_MIN = 0.02546648; V_STAR = 30.0; }
  else { fprintf(stderr, "Unknown curve: %s\n", curve.c_str()); return 1; }

  auto t_all0 = std::chrono::steady_clock::now();
  printf("=== AB5 Step 3A: %s (BOTH sheets) 28,000d 6D LLL + EXACT RATIONAL GS CERTIFIER ===\n", curve.c_str());

  std::ifstream ifs(aj_json);
  if (!ifs) { fprintf(stderr, "Cannot open %s\n", aj_json.c_str()); return 1; }
  std::stringstream ss; ss << ifs.rdbuf();
  std::string txt = ss.str();

  auto wR1_s = extract_json_strings_after(txt, "wR1", 2);
  auto wR2_s = extract_json_strings_after(txt, "wR2", 2);
  auto zB_s = extract_json_strings_after(txt, "zB", 8);
  auto zPneg_s = extract_json_strings_after(txt, "z_Plim_neg", 2);
  auto zPpos_s = extract_json_strings_after(txt, "z_Plim_pos", 2);

  const mpfr_prec_t PREC = 94000;
  mpfr_t zB[4][2], wT[2][2], zP[2][2]; // zP[0]=neg, zP[1]=pos
  for (int i = 0; i < 4; ++i)
    for (int k = 0; k < 2; ++k) {
      mpfr_init2(zB[i][k], PREC); mpfr_set_str(zB[i][k], zB_s[2 * i + k].c_str(), 10, MPFR_RNDN);
    }
  for (int k = 0; k < 2; ++k) {
    mpfr_init2(wT[0][k], PREC); mpfr_set_str(wT[0][k], wR1_s[k].c_str(), 10, MPFR_RNDN);
    mpfr_init2(wT[1][k], PREC); mpfr_set_str(wT[1][k], wR2_s[k].c_str(), 10, MPFR_RNDN);
    mpfr_init2(zP[0][k], PREC); mpfr_set_str(zP[0][k], zPneg_s[k].c_str(), 10, MPFR_RNDN);
    mpfr_init2(zP[1][k], PREC); mpfr_set_str(zP[1][k], zPpos_s[k].c_str(), 10, MPFR_RNDN);
  }

  double w00 = mpfr_get_d(wT[0][0], MPFR_RNDN), w01 = mpfr_get_d(wT[1][0], MPFR_RNDN);
  double w10 = mpfr_get_d(wT[0][1], MPFR_RNDN), w11 = mpfr_get_d(wT[1][1], MPFR_RNDN);
  double detW = w00 * w11 - w01 * w10;
  double iW[2][2] = {{w11 / detW, -w01 / detW}, {-w10 / detW, w00 / detW}};
  double cm_raw = 0.0;
  for (int i = 0; i < 4; ++i) {
    double b0 = mpfr_get_d(zB[i][0], MPFR_RNDN), b1 = mpfr_get_d(zB[i][1], MPFR_RNDN);
    cm_raw += std::abs(iW[0][0] * b0 + iW[0][1] * b1) + std::abs(iW[1][0] * b0 + iW[1][1] * b1);
  }
  double c0_raw = 0.0;
  for (int sh = 0; sh < 2; ++sh) {
    double p0 = mpfr_get_d(zP[sh][0], MPFR_RNDN), p1 = mpfr_get_d(zP[sh][1], MPFR_RNDN);
    c0_raw = std::max(c0_raw, std::abs(iW[0][0] * p0 + iW[0][1] * p1) + std::abs(iW[1][0] * p0 + iW[1][1] * p1) + 1.0);
  }
  long cm_ceil = (long)std::ceil(cm_raw + 0.1);
  long c0_ceil = (long)std::ceil(c0_raw + 0.1);
  printf("  Period lattice bound: c_m=%ld, c_0=%ld\n", cm_ceil, c0_ceil);

  // Reduce 3 shared lattices: C = 10^27460, C = 10^24, C = 10^16
  int C_exps[3] = {27460, 24, 16};
  SharedLatticeReduction S[3];
  for (int s = 0; s < 3; ++s) {
    build_and_reduce_lattice(C_exps[s], zB, wT, PREC, S[s]);
    printf("  [Shared Lattice Stage %d | C=10^%d] LLL=%.2fs (%d swaps) | base-cert=%.2fs | detU=%+d D6==D2=%s\n",
           s + 1, C_exps[s], S[s].time_lll_s, S[s].swaps, S[s].time_base_cert_s,
           S[s].det_U, S[s].exact_gram_det_identity ? "PASS" : "FAIL");
    fflush(stdout);
  }

  const char *sh_names[2] = {"neg", "pos"};
  double zb_d[4][2];
  for (int i = 0; i < 4; ++i) for (int k = 0; k < 2; ++k) zb_d[i][k] = mpfr_get_d(zB[i][k], MPFR_RNDN);
  double thresh_L2 = K_L2 / (V_STAR * V_STAR);
  double wide_thresh = 10.0 * thresh_L2;

  std::ofstream jf(out_json);
  jf << "{\n";
  jf << "  \"mission\": \"AB5_Step3A_Exact_GS_LLL\",\n";
  jf << "  \"curve\": \"" << curve << "\",\n";
  jf << "  \"target_log10_M0\": 9135.0,\n";
  jf << "  \"constants\": {\"K_L2\": " << K_L2 << ", \"C_h\": " << C_h
     << ", \"lambda_min_H\": " << LAMBDA_MIN << ", \"v_star\": " << V_STAR
     << ", \"c_m\": " << cm_ceil << ", \"c_0\": " << c0_ceil << "},\n";
  jf << "  \"sheets\": {\n";

  for (int sh = 0; sh < 2; ++sh) {
    mpz_t M_cur; __gmpz_init(M_cur); __gmpz_ui_pow_ui(M_cur, 10, 9135);
    std::vector<ExactStageCert> certs;
    for (int s = 0; s < 3; ++s) {
      auto cert = certify_target_on_lattice(s + 1, C_exps[s], S[s], zP[sh], M_cur, PREC,
                                            cm_ceil, c0_ceil, K_L2, C_h, LAMBDA_MIN, s > 0);
      printf("    [sheet=%s Stage %d] M_in=10^%.1f -> L_lower=10^%.1f -> M_out=%lld (ineq=PASS)\n",
             sh_names[sh], s + 1, cert.log10_M_in, cert.log10_L_lower, (long long)cert.M_out_int);
      __gmpz_set_si(M_cur, (long)cert.M_out_int);
      certs.push_back(cert);
    }
    __gmpz_clear(M_cur);

    auto t_box0 = std::chrono::steady_clock::now();
    int B_BOX = std::max((int)certs.back().M_out_int + 2, 42);
    double zp_d[2] = {mpfr_get_d(zP[sh][0], MPFR_RNDN), mpfr_get_d(zP[sh][1], MPFR_RNDN)};
    double best_dist_L2 = 1e300, best_dist_inf = 1e300;
    int best_n[4] = {0, 0, 0, 0};
    int64_t total_checked = 0, hits_below_thresh = 0;
    std::vector<NearHit> near_hits;

    for (int n1 = -B_BOX; n1 <= B_BOX; ++n1) {
      double s10 = n1 * zb_d[0][0] - zp_d[0], s11 = n1 * zb_d[0][1] - zp_d[1];
      for (int n2 = -B_BOX; n2 <= B_BOX; ++n2) {
        double s20 = s10 + n2 * zb_d[1][0], s21 = s11 + n2 * zb_d[1][1];
        for (int n3 = -B_BOX; n3 <= B_BOX; ++n3) {
          double s30 = s20 + n3 * zb_d[2][0], s31 = s21 + n3 * zb_d[2][1];
          for (int n4 = -B_BOX; n4 <= B_BOX; ++n4) {
            double v0 = s30 + n4 * zb_d[3][0];
            double v1 = s31 + n4 * zb_d[3][1];
            double c0 = iW[0][0] * v0 + iW[0][1] * v1;
            double c1 = iW[1][0] * v0 + iW[1][1] * v1;
            double m0 = std::nearbyint(c0), m1 = std::nearbyint(c1);
            double r0 = v0 - m0 * w00 - m1 * w01;
            double r1 = v1 - m0 * w10 - m1 * w11;
            double d_inf = std::max(std::abs(r0), std::abs(r1));
            double d_l2 = std::hypot(r0, r1);
            total_checked++;
            if (d_l2 < thresh_L2) hits_below_thresh++;
            if (d_l2 < wide_thresh) near_hits.push_back({{n1, n2, n3, n4}, d_l2, d_inf});
            if (d_l2 < best_dist_L2) {
              best_dist_L2 = d_l2; best_dist_inf = d_inf;
              best_n[0] = n1; best_n[1] = n2; best_n[2] = n3; best_n[3] = n4;
            }
          }
        }
      }
    }
    double dt_box = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_box0).count();
    printf("    [sheet=%s Box [-%d,%d]^4] %lld pts in %.2fs | thresh=%.4e | hits=%lld | near(10x)=%zu | closest=%e at [%d,%d,%d,%d]\n",
           sh_names[sh], B_BOX, B_BOX, (long long)total_checked, dt_box, thresh_L2,
           (long long)hits_below_thresh, near_hits.size(), best_dist_L2,
           best_n[0], best_n[1], best_n[2], best_n[3]);
    fflush(stdout);

    jf << "    \"" << sh_names[sh] << "\": {\n";
    jf << "      \"stages\": [\n";
    for (size_t i = 0; i < certs.size(); ++i) {
      const auto &c = certs[i];
      jf << "        {\"stage\": " << c.stage_id << ", \"C_exp\": " << c.C_exp
         << ", \"log10_M_in\": " << c.log10_M_in << ", \"M_out\": " << c.M_out_int
         << ", \"swaps\": " << c.swaps << ", \"time_lll_s\": " << c.time_lll_s
         << ", \"time_cert_s\": " << c.time_cert_s
         << ", \"exact_basis_membership\": true, \"exact_det_U\": " << c.det_U
         << ", \"exact_D6_eq_Delta2\": true, \"exact_ineq_certified\": true"
         << ", \"dist_alpha6\": " << c.dist_alpha6 << ", \"log10_L_lower\": " << c.log10_L_lower << "}"
         << (i + 1 < certs.size() ? "," : "") << "\n";
    }
    jf << "      ],\n";
    jf << "      \"exhaustive_box_scan\": {\n";
    jf << "        \"box_radius\": " << B_BOX << ", \"points_checked\": " << total_checked
       << ", \"time_s\": " << dt_box << ", \"threshold_L2\": " << thresh_L2
       << ", \"hits_below_threshold\": " << hits_below_thresh
       << ", \"closest_n\": [" << best_n[0] << "," << best_n[1] << "," << best_n[2] << "," << best_n[3]
       << "], \"closest_dist_L2\": " << best_dist_L2 << ",\n";
    jf << "        \"near_hits_10x\": [\n";
    for (size_t i = 0; i < near_hits.size(); ++i) {
      const auto &h = near_hits[i];
      jf << "          {\"n\": [" << h.n[0] << "," << h.n[1] << "," << h.n[2] << "," << h.n[3]
         << "], \"dist_L2\": " << h.d_l2 << ", \"dist_inf\": " << h.d_inf << "}"
         << (i + 1 < near_hits.size() ? "," : "") << "\n";
    }
    jf << "        ]\n      }\n    }" << (sh == 0 ? "," : "") << "\n";
  }

  double dt_all = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();
  jf << "  },\n  \"total_time_s\": " << dt_all << "\n}\n";
  jf.close();
  printf("  Saved %s in %.2fs!\n", out_json.c_str(), dt_all);

  for (int i = 0; i < 4; ++i) for (int k = 0; k < 2; ++k) mpfr_clear(zB[i][k]);
  for (int i = 0; i < 2; ++i) for (int k = 0; k < 2; ++k) mpfr_clear(wT[i][k]);
  for (int sh = 0; sh < 2; ++sh) for (int k = 0; k < 2; ++k) mpfr_clear(zP[sh][k]);
  return 0;
}
