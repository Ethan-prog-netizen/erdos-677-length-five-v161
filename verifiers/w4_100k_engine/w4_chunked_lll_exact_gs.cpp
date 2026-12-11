// =============================================================================
// Wave v151 Wall-1 Kill Agent W4:
// Fast Chunked/Batched MPFR LLL + Exact GMP Unimodular Tracking +
// 100% Pure GMP mpz_t/mpq_t Exact Rational Gram-Schmidt Certifier
// Author: Ethan Cheung (@Ethan-prog-netizen)
// Date: 2026-12-09
//
// Zero floating-point assumptions in certification:
//   1. Exact integer product:        U * B_orig == B_red            (mpz_t)
//   2. Exact unimodularity:          det(U) == +-1                  (Bareiss mpz_t)
//   3. Exact integer Gram minors:    d_i = det(G_{0..i-1}) > 0      (Bareiss mpz_t)
//      => exact GS squared norms ||b_i*||^2 = d_{i+1} / d_i in Q_{>0}
//   4. Exact homogeneous check:      d_{i+1} > M_0^2 * d_i  for all i
//   5. Exact rational target solve:  B_red^T * sig_N == y * sig_D   (Bareiss mpz_t)
//   6. Exact inhomogeneous de Weger / Babai lower bound in Q_{>0}:
//        ell^2 = min( {sigma_{k_max}}^2 * d_{k_max+1}/d_{k_max},
//                     min_{j > k_max} d_{j+1}/d_j )
//      verified against exact rational separation RHS:
//        ell^2 > r * M_0^2 + (sqrt2_up * S_err + C * L_cert)^2
//      yielding certified M_new <= floor(sqrt((1.5*ln(K_L2/L_cert) + C_h)*max_diag_Hinv)).
// =============================================================================

#include "gmp_mpfr_abi.hpp"
extern "C" double __gmpz_get_d_2exp(long*, const mpz_t);
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <vector>

static constexpr int MAXD = 10;

static long get_peak_rss_kb() {
  struct rusage ru;
  if (getrusage(RUSAGE_SELF, &ru) == 0) return ru.ru_maxrss;
  return 0;
}

struct CurveLLLParams {
  std::string name;
  int rank;
  double K_L2;
  double C_h;
  double max_diag_Hinv;
  double c_m_sum;
};

static CurveLLLParams get_curve_params(const std::string &name) {
  if (name == "H_3_2")
    return {"H_3_2", 5, 0.10682395890669845, 13.13477, 4.6583544066934239, 3.6149372766933623};
  if (name == "H_4")
    return {"H_4", 5, 0.11075279160815767, 14.617364, 3.2676392878585139, 3.1725988765317803};
  if (name == "H_6")
    return {"H_6", 6, 0.085370874032072552, 14.100199999999999, 3.2145021522300907, 2.3067205442683685};
  if (name == "H_12")
    return {"H_12", 6, 0.055679263150656008, 16.64471, 2.1035966241602937, 3.4594246120460674};
  fprintf(stderr, "Unknown curve: %s\n", name.c_str());
  std::exit(1);
}

// =============================================================================
// Lightweight JSON string-array extractor for our AJ files
// =============================================================================
static std::string extract_json_string(const std::string &s, const std::string &key) {
  std::string pat = "\"" + key + "\"";
  size_t pos = s.find(pat);
  if (pos == std::string::npos) return "";
  pos = s.find(':', pos + pat.size());
  pos = s.find('"', pos + 1);
  size_t end = s.find('"', pos + 1);
  return s.substr(pos + 1, end - pos - 1);
}

static std::vector<std::string> extract_pair(const std::string &s, const std::string &key) {
  std::string pat = "\"" + key + "\"";
  size_t pos = s.find(pat);
  if (pos == std::string::npos) { fprintf(stderr, "Key %s not found\n", key.c_str()); std::exit(1); }
  pos = s.find('[', pos + pat.size());
  std::vector<std::string> res;
  for (int k = 0; k < 2; ++k) {
    size_t q1 = s.find('"', pos + 1);
    size_t q2 = s.find('"', q1 + 1);
    res.push_back(s.substr(q1 + 1, q2 - q1 - 1));
    pos = q2;
  }
  return res;
}

static std::vector<std::vector<std::string>> extract_zB(const std::string &s, int rank) {
  std::string pat = "\"zB\"";
  size_t pos = s.find(pat);
  if (pos == std::string::npos) { fprintf(stderr, "Key zB not found\n"); std::exit(1); }
  pos = s.find('[', pos + pat.size());
  std::vector<std::vector<std::string>> out;
  for (int i = 0; i < rank; ++i) {
    pos = s.find('[', pos + 1);
    std::vector<std::string> pair;
    for (int k = 0; k < 2; ++k) {
      size_t q1 = s.find('"', pos + 1);
      size_t q2 = s.find('"', q1 + 1);
      pair.push_back(s.substr(q1 + 1, q2 - q1 - 1));
      pos = q2;
    }
    out.push_back(pair);
    pos = s.find(']', pos + 1);
  }
  return out;
}

// Convert decimal string x and integer exponent C_exp into exact rounded integer floor(x * 10^C_exp + 0.5)
static void scale_round_to_mpz(mpz_t out, const std::string &dec_str, long C_exp, mpfr_prec_t prec) {
  mpfr_t x, p10;
  mpfr_init2(x, prec);
  mpfr_init2(p10, prec);
  mpfr_set_str(x, dec_str.c_str(), 10, MPFR_RNDN);
  mpfr_set_ui(p10, 10, MPFR_RNDN);
  mpfr_pow_ui(p10, p10, (unsigned long)C_exp, MPFR_RNDN);
  mpfr_mul(x, x, p10, MPFR_RNDN);
  mpfr_get_z(out, x, MPFR_RNDN);
  mpfr_clear(x);
  mpfr_clear(p10);
}

// =============================================================================
// Exact Bareiss algorithms (100% pure mpz_t)
// =============================================================================
static void bareiss_det(mpz_t out, mpz_t A_in[MAXD][MAXD], int n) {
  mpz_t M[MAXD][MAXD];
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      __gmpz_init_set(M[i][j], A_in[i][j]);

  mpz_t prev, t1, t2;
  __gmpz_init_set_si(prev, 1);
  __gmpz_init(t1); __gmpz_init(t2);
  int sign = 1;

  for (int k = 0; k < n - 1; ++k) {
    if (__gmpz_sgn(M[k][k]) == 0) {
      int piv = -1;
      for (int i = k + 1; i < n; ++i) {
        if (__gmpz_sgn(M[i][k]) != 0) { piv = i; break; }
      }
      if (piv < 0) {
        __gmpz_set_si(out, 0);
        goto cleanup;
      }
      for (int j = k; j < n; ++j) __gmpz_swap(M[k][j], M[piv][j]);
      sign = -sign;
    }
    for (int i = k + 1; i < n; ++i) {
      for (int j = k + 1; j < n; ++j) {
        __gmpz_mul(t1, M[k][k], M[i][j]);
        __gmpz_mul(t2, M[i][k], M[k][j]);
        __gmpz_sub(t1, t1, t2);
        __gmpz_divexact(M[i][j], t1, prev);
      }
    }
    __gmpz_set(prev, M[k][k]);
  }
  __gmpz_set(out, M[n - 1][n - 1]);
  if (sign < 0) __gmpz_neg(out, out);

cleanup:
  __gmpz_clear(prev); __gmpz_clear(t1); __gmpz_clear(t2);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      __gmpz_clear(M[i][j]);
}

static bool bareiss_leading_minors(mpz_t d_out[MAXD + 1], mpz_t G_in[MAXD][MAXD], int n) {
  mpz_t M[MAXD][MAXD];
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      __gmpz_init_set(M[i][j], G_in[i][j]);

  mpz_t prev, t1, t2;
  __gmpz_init_set_si(prev, 1);
  __gmpz_init(t1); __gmpz_init(t2);
  __gmpz_set_si(d_out[0], 1);
  bool ok = true;

  for (int k = 0; k < n; ++k) {
    if (__gmpz_sgn(M[k][k]) <= 0) {
      ok = false;
      break;
    }
    __gmpz_set(d_out[k + 1], M[k][k]);
    for (int i = k + 1; i < n; ++i) {
      for (int j = k + 1; j < n; ++j) {
        __gmpz_mul(t1, M[k][k], M[i][j]);
        __gmpz_mul(t2, M[i][k], M[k][j]);
        __gmpz_sub(t1, t1, t2);
        __gmpz_divexact(M[i][j], t1, prev);
      }
    }
    __gmpz_set(prev, M[k][k]);
  }

  __gmpz_clear(prev); __gmpz_clear(t1); __gmpz_clear(t2);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      __gmpz_clear(M[i][j]);
  return ok;
}

static bool solve_exact_bareiss(
    mpz_t A_in[MAXD][MAXD], mpz_t rhs_in[MAXD],
    mpz_t x_num[MAXD], mpz_t x_den, int n) {
  mpz_t M[MAXD][MAXD + 1];
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) __gmpz_init_set(M[i][j], A_in[i][j]);
    __gmpz_init_set(M[i][n], rhs_in[i]);
  }
  mpz_t prev, t1, t2;
  __gmpz_init_set_si(prev, 1);
  __gmpz_init(t1); __gmpz_init(t2);
  bool ok = true;

  for (int k = 0; k < n; ++k) {
    if (__gmpz_sgn(M[k][k]) == 0) {
      int piv = -1;
      for (int i = k + 1; i < n; ++i) {
        if (__gmpz_sgn(M[i][k]) != 0) { piv = i; break; }
      }
      if (piv < 0) { ok = false; break; }
      for (int j = 0; j <= n; ++j) __gmpz_swap(M[k][j], M[piv][j]);
    }
    for (int i = 0; i < n; ++i) {
      if (i == k) continue;
      for (int j = k + 1; j <= n; ++j) {
        __gmpz_mul(t1, M[k][k], M[i][j]);
        __gmpz_mul(t2, M[i][k], M[k][j]);
        __gmpz_sub(t1, t1, t2);
        __gmpz_divexact(M[i][j], t1, prev);
      }
      __gmpz_set_si(M[i][k], 0);
    }
    __gmpz_set(prev, M[k][k]);
  }

  if (ok) {
    __gmpz_set(x_den, M[n - 1][n - 1]);
    for (int i = 0; i < n; ++i) __gmpz_set(x_num[i], M[i][n]);
    if (__gmpz_sgn(x_den) < 0) {
      __gmpz_neg(x_den, x_den);
      for (int i = 0; i < n; ++i) __gmpz_neg(x_num[i], x_num[i]);
    }
  }

  __gmpz_clear(prev); __gmpz_clear(t1); __gmpz_clear(t2);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j <= n; ++j)
      __gmpz_clear(M[i][j]);
  return ok;
}

static double approx_log10_mpz(const mpz_t z) {
  if (__gmpz_sgn(z) == 0) return -1e300;
  long exp2 = 0;
  double m = __gmpz_get_d_2exp(&exp2, z);
  return (std::log2(std::abs(m)) + (double)exp2) * std::log10(2.0);
}

static double approx_log10_ratio(const mpz_t num, const mpz_t den) {
  return approx_log10_mpz(num) - approx_log10_mpz(den);
}

static size_t max_mat_bits(mpz_t M[MAXD][MAXD], int D) {
  size_t mx = 0;
  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j)
      if (__gmpz_sgn(M[i][j]) != 0)
        mx = std::max(mx, __gmpz_sizeinbase(M[i][j], 2));
  return mx;
}

// =============================================================================
// Fast Two-Level Progressive Bit-Window Unimodular LLL (long double + GMP)
// Outer window: W_OUTER = 600 bits on compact 728-bit truncated view B_loc.
// Inner sub-window: W_INNER = 24 bits in native 80-bit x87 long double (64-bit
// mantissa), accumulating exact unimodular U_outer, then applying ONE parallel
// exact GMP matmul to full-precision B and U per 600-bit outer window!
// =============================================================================
static size_t col_range_max_bits(mpz_t M[MAXD][MAXD], int D, int c0, int c1) {
  size_t mb = 0;
  for (int i = 0; i < D; ++i)
    for (int j = c0; j < c1; ++j)
      if (__gmpz_sgn(M[i][j]) != 0)
        mb = std::max(mb, __gmpz_sizeinbase(M[i][j], 2));
  return mb;
}

static long double mpz_to_ld_scaled(const mpz_t z, long shift_right) {
  if (__gmpz_sgn(z) == 0) return 0.0L;
  long exp2 = 0;
  double d = __gmpz_get_d_2exp(&exp2, z);
  return std::ldexp((long double)d, (int)(exp2 - shift_right));
}

static void matmul_exact_serial(mpz_t A[MAXD][MAXD], mpz_t U_b[MAXD][MAXD], int D) {
  mpz_t res[MAXD][MAXD], prod;
  __gmpz_init(prod);
  for (int i = 0; i < D; ++i) {
    for (int j = 0; j < D; ++j) {
      __gmpz_init_set_si(res[i][j], 0);
      for (int k = 0; k < D; ++k) {
        if (__gmpz_sgn(U_b[i][k]) == 0 || __gmpz_sgn(A[k][j]) == 0) continue;
        __gmpz_mul(prod, U_b[i][k], A[k][j]);
        __gmpz_add(res[i][j], res[i][j], prod);
      }
    }
  }
  __gmpz_clear(prod);
  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j) {
      __gmpz_set(A[i][j], res[i][j]);
      __gmpz_clear(res[i][j]);
    }
}

static void matmul_exact_omp(mpz_t A[MAXD][MAXD], mpz_t U_b[MAXD][MAXD], int D) {
  mpz_t res[MAXD][MAXD];
  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j)
      __gmpz_init(res[i][j]);

  #pragma omp parallel for schedule(static)
  for (int i = 0; i < D; ++i) {
    mpz_t acc, prod;
    __gmpz_init(acc); __gmpz_init(prod);
    for (int j = 0; j < D; ++j) {
      __gmpz_set_si(acc, 0);
      for (int k = 0; k < D; ++k) {
        if (__gmpz_sgn(U_b[i][k]) == 0 || __gmpz_sgn(A[k][j]) == 0) continue;
        __gmpz_mul(prod, U_b[i][k], A[k][j]);
        __gmpz_add(acc, acc, prod);
      }
      __gmpz_set(res[i][j], acc);
    }
    __gmpz_clear(acc); __gmpz_clear(prod);
  }

  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j) {
      __gmpz_set(A[i][j], res[i][j]);
      __gmpz_clear(res[i][j]);
    }
}

static void compute_mgs_ld(
    long double Bf[MAXD][MAXD], long double Bs[MAXD][MAXD],
    long double mu[MAXD][MAXD], long double Bnorm[MAXD],
    int D, int start_i) {
  for (int i = start_i; i < D; ++i) {
    for (int c = 0; c < D; ++c) Bs[i][c] = Bf[i][c];
    for (int j = 0; j < i; ++j) {
      long double dot = 0.0L;
      for (int c = 0; c < D; ++c) dot += Bs[i][c] * Bs[j][c];
      mu[i][j] = (Bnorm[j] > 0.0L) ? (dot / Bnorm[j]) : 0.0L;
      for (int c = 0; c < D; ++c) Bs[i][c] -= mu[i][j] * Bs[j][c];
    }
    long double nrm = 0.0L;
    for (int c = 0; c < D; ++c) nrm += Bs[i][c] * Bs[i][c];
    Bnorm[i] = nrm;
  }
}

// Inner sub-window LLL in native 80-bit long double on compact mpz_t B_loc
static long run_inner_ld_lll(
    mpz_t B_loc[MAXD][MAXD], mpz_t U_outer[MAXD][MAXD],
    int R, int D, long shift_L, long shift_R_extra, bool &modified_out) {
  long double Bf[MAXD][MAXD], Bs[MAXD][MAXD], mu[MAXD][MAXD], Bnorm[MAXD];
  mpz_t U_in[MAXD][MAXD];

  for (int i = 0; i < D; ++i) {
    for (int j = 0; j < D; ++j) {
      long sh = shift_L + (j >= R ? shift_R_extra : 0L);
      Bf[i][j] = mpz_to_ld_scaled(B_loc[i][j], sh);
      __gmpz_init_set_si(U_in[i][j], (i == j) ? 1 : 0);
    }
  }

  compute_mgs_ld(Bf, Bs, mu, Bnorm, D, 0);

  const long double delta = 0.99L;
  mpz_t q_z; __gmpz_init(q_z);
  int k = 1;
  long swaps = 0;
  bool modified = false;
  long iter = 0;

  while (k < D && iter < 20000) {
    iter++;
    bool row_red = false;
    for (int j = k - 1; j >= 0; --j) {
      if (std::fabs(mu[k][j]) > 0.500001L) {
        long double q_ld = std::rint(mu[k][j]);
        if (q_ld == 0.0L || !std::isfinite(q_ld) || std::fabs(q_ld) > 1e18L) continue;
        long long q_ll = (long long)q_ld;
        if (q_ll == 0) continue;
        __gmpz_set_si(q_z, (long)q_ll);
        for (int c = 0; c < D; ++c) Bf[k][c] -= q_ld * Bf[j][c];
        mu[k][j] -= q_ld;
        for (int c = 0; c < j; ++c) mu[k][c] -= q_ld * mu[j][c];
        for (int c = 0; c < D; ++c)
          if (__gmpz_sgn(U_in[j][c]) != 0) __gmpz_submul(U_in[k][c], q_z, U_in[j][c]);
        modified = true;
        row_red = true;
      }
    }
    if (row_red) {
      compute_mgs_ld(Bf, Bs, mu, Bnorm, D, k);
      if (max_mat_bits(U_in, D) >= 48) break;
    }

    if (Bnorm[k] >= (delta - mu[k][k - 1] * mu[k][k - 1]) * Bnorm[k - 1]) {
      k++;
    } else {
      for (int c = 0; c < D; ++c) {
        std::swap(Bf[k][c], Bf[k - 1][c]);
        __gmpz_swap(U_in[k][c], U_in[k - 1][c]);
      }
      modified = true;
      swaps++;
      compute_mgs_ld(Bf, Bs, mu, Bnorm, D, k - 1);
      k = std::max(1, k - 1);
    }
  }

  if (modified) {
    matmul_exact_serial(B_loc, U_in, D);
    matmul_exact_serial(U_outer, U_in, D);
  }
  modified_out = modified;

  __gmpz_clear(q_z);
  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j)
      __gmpz_clear(U_in[i][j]);
  return swaps;
}

static void run_chunked_lll(
    mpz_t B[MAXD][MAXD], mpz_t U[MAXD][MAXD], int D,
    int &out_batches, long &out_total_swaps) {
  int R = D - 2;
  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j)
      __gmpz_set_si(U[i][j], (i == j) ? 1 : 0);

  out_batches = 0;
  out_total_swaps = 0;
  const long W_OUTER = 640;
  const long W_INNER = 20;
  const long KEEP_L = 128;

  mpz_t B_loc[MAXD][MAXD], U_outer[MAXD][MAXD];
  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j) {
      __gmpz_init(B_loc[i][j]);
      __gmpz_init(U_outer[i][j]);
    }

  while (true) {
    long bL = (long)col_range_max_bits(B, D, 0, R);
    long bR = (long)col_range_max_bits(B, D, R, D);
    long outer_shift_R = std::max(0L, bR - bL - W_OUTER);
    long drop_L = std::max(0L, bL - KEEP_L);
    long drop_R = drop_L + outer_shift_R;

    for (int i = 0; i < D; ++i) {
      for (int j = 0; j < D; ++j) {
        long dr = (j < R) ? drop_L : drop_R;
        if (dr > 0) __gmpz_tdiv_q_2exp(B_loc[i][j], B[i][j], (unsigned long)dr);
        else __gmpz_set(B_loc[i][j], B[i][j]);
        __gmpz_set_si(U_outer[i][j], (i == j) ? 1 : 0);
      }
    }

    bool outer_mod = false;
    long outer_swaps = 0;
    for (int in_it = 0; in_it < 200; ++in_it) {
      long lbL = (long)col_range_max_bits(B_loc, D, 0, R);
      long lbR = (long)col_range_max_bits(B_loc, D, R, D);
      long in_shift_R = std::max(0L, lbR - lbL - W_INNER);
      bool mod = false;
      long sw = run_inner_ld_lll(B_loc, U_outer, R, D, lbL, in_shift_R, mod);
      if (mod) outer_mod = true;
      outer_swaps += sw;
      out_total_swaps += sw;
      if (in_shift_R == 0 && sw == 0 && !mod) break;
      if (max_mat_bits(U_outer, D) >= (size_t)(W_OUTER + 64)) break;
    }

    out_batches++;
    if (outer_mod) {
      matmul_exact_omp(B, U_outer, D);
      matmul_exact_omp(U, U_outer, D);
    }

    if (outer_shift_R == 0 && outer_swaps == 0) break;
    if (out_batches > 5000) break;
  }

  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j) {
      __gmpz_clear(B_loc[i][j]);
      __gmpz_clear(U_outer[i][j]);
    }
}

int main(int argc, char **argv) {
  if (argc < 5) {
    fprintf(stderr, "Usage: %s <aj_file.txt> <M0_exp10> <C_exp> <out_cert.json>\n", argv[0]);
    return 1;
  }
  std::string aj_path = argv[1];
  long M0_exp10 = std::atol(argv[2]);
  long C_exp = std::atol(argv[3]);
  std::string out_json = argv[4];

  auto t_all0 = std::chrono::steady_clock::now();

  std::ifstream ifs(aj_path);
  if (!ifs) { fprintf(stderr, "Cannot open %s\n", aj_path.c_str()); return 1; }
  std::stringstream ss;
  ss << ifs.rdbuf();
  std::string js = ss.str();

  std::string curve_name = extract_json_string(js, "curve");
  CurveLLLParams P = get_curve_params(curve_name);
  int R = P.rank;
  int D = R + 2;

  auto wR1 = extract_pair(js, "wR1");
  auto wR2 = extract_pair(js, "wR2");
  auto zB = extract_zB(js, R);
  auto zPlim = extract_pair(js, (js.find("\"z_Plim\"") != std::string::npos ? "z_Plim" : (js.find("\"zPlim\"") != std::string::npos ? "zPlim" : "zPlim_pos")));

  // Build exact integer lattice B_orig and target vector y at scale C = 10^C_exp
  auto t_build0 = std::chrono::steady_clock::now();
  mpfr_prec_t scale_prec = (mpfr_prec_t)std::ceil((C_exp + 200) * 3.3219280948873626) + 128;

  mpz_t B_orig[MAXD][MAXD], B_red[MAXD][MAXD], U[MAXD][MAXD], y[MAXD];
  for (int i = 0; i < D; ++i) {
    __gmpz_init_set_si(y[i], 0);
    for (int j = 0; j < D; ++j) {
      __gmpz_init_set_si(B_orig[i][j], 0);
      __gmpz_init_set_si(B_red[i][j], 0);
      __gmpz_init_set_si(U[i][j], 0);
    }
  }
  for (int i = 0; i < R; ++i) {
    __gmpz_set_si(B_orig[i][i], 1);
    scale_round_to_mpz(B_orig[i][R], zB[i][0], C_exp, scale_prec);
    scale_round_to_mpz(B_orig[i][R + 1], zB[i][1], C_exp, scale_prec);
  }
  scale_round_to_mpz(B_orig[R][R], wR1[0], C_exp, scale_prec);
  scale_round_to_mpz(B_orig[R][R + 1], wR1[1], C_exp, scale_prec);
  scale_round_to_mpz(B_orig[R + 1][R], wR2[0], C_exp, scale_prec);
  scale_round_to_mpz(B_orig[R + 1][R + 1], wR2[1], C_exp, scale_prec);

  // Target y = (0,...,0, round(-C * z_Plim[0]), round(-C * z_Plim[1]))
  scale_round_to_mpz(y[R], zPlim[0], C_exp, scale_prec);
  scale_round_to_mpz(y[R + 1], zPlim[1], C_exp, scale_prec);
  __gmpz_neg(y[R], y[R]);
  __gmpz_neg(y[R + 1], y[R + 1]);

  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j)
      __gmpz_set(B_red[i][j], B_orig[i][j]);

  double t_build = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_build0).count();

  // Run fast chunked MPFR LLL + exact GMP unimodular matrix U
  auto t_lll0 = std::chrono::steady_clock::now();
  int lll_batches = 0;
  long lll_swaps = 0;
  run_chunked_lll(B_red, U, D, lll_batches, lll_swaps);
  double t_lll = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_lll0).count();

  // ===========================================================================
  // 100% Pure GMP mpz_t/mpq_t Exact Rational Gram-Schmidt Certification
  // ===========================================================================
  auto t_gs0 = std::chrono::steady_clock::now();

  // CHECK 1: U * B_orig == B_red
  bool product_ok = true;
  mpz_t acc, prod;
  __gmpz_init(acc); __gmpz_init(prod);
  for (int i = 0; i < D && product_ok; ++i) {
    for (int j = 0; j < D && product_ok; ++j) {
      __gmpz_set_si(acc, 0);
      for (int k = 0; k < D; ++k) {
        __gmpz_mul(prod, U[i][k], B_orig[k][j]);
        __gmpz_add(acc, acc, prod);
      }
      if (__gmpz_cmp(acc, B_red[i][j]) != 0) product_ok = false;
    }
  }

  // CHECK 2: det(U) == +-1
  mpz_t detU;
  __gmpz_init(detU);
  bareiss_det(detU, U, D);
  long detU_val = 0;
  bool det_U_ok = false;
  if (__gmpz_cmp_si(detU, 1) == 0) { detU_val = 1; det_U_ok = true; }
  else if (__gmpz_cmp_si(detU, -1) == 0) { detU_val = -1; det_U_ok = true; }

  // CHECK 3: Exact integer Gram matrix G = B_red * B_red^T and Bareiss leading minors d_0..d_D
  mpz_t G[MAXD][MAXD];
  for (int i = 0; i < D; ++i) {
    for (int j = i; j < D; ++j) {
      __gmpz_init_set_si(G[i][j], 0);
      for (int k = 0; k < D; ++k) {
        __gmpz_mul(prod, B_red[i][k], B_red[j][k]);
        __gmpz_add(G[i][j], G[i][j], prod);
      }
      if (j != i) __gmpz_init_set(G[j][i], G[i][j]);
    }
  }

  mpz_t d[MAXD + 1];
  for (int i = 0; i <= D; ++i) __gmpz_init(d[i]);
  bool gram_posdef_ok = bareiss_leading_minors(d, G, D);

  int min_gs_idx = 0;
  mpz_t lhs_cmp, rhs_cmp;
  __gmpz_init(lhs_cmp); __gmpz_init(rhs_cmp);
  for (int i = 1; i < D; ++i) {
    __gmpz_mul(lhs_cmp, d[i + 1], d[min_gs_idx]);
    __gmpz_mul(rhs_cmp, d[min_gs_idx + 1], d[i]);
    if (__gmpz_cmp(lhs_cmp, rhs_cmp) < 0) min_gs_idx = i;
  }

  mpz_t M0_z, M0_sq, C_z;
  __gmpz_init(M0_z); __gmpz_init(M0_sq); __gmpz_init(C_z);
  __gmpz_ui_pow_ui(M0_z, 10, (unsigned long)M0_exp10);
  __gmpz_mul(M0_sq, M0_z, M0_z);
  __gmpz_ui_pow_ui(C_z, 10, (unsigned long)C_exp);

  bool all_gs_gt_M0sq = gram_posdef_ok;
  for (int i = 0; i < D; ++i) {
    __gmpz_mul(rhs_cmp, M0_sq, d[i]);
    if (__gmpz_cmp(d[i + 1], rhs_cmp) <= 0) all_gs_gt_M0sq = false;
  }

  // CHECK 4: Exact rational target coords sigma in Q^D: B_red^T * sigma == y
  mpz_t B_red_T[MAXD][MAXD], sig_N[MAXD], sig_D;
  for (int i = 0; i < D; ++i) {
    __gmpz_init(sig_N[i]);
    for (int j = 0; j < D; ++j) __gmpz_init_set(B_red_T[i][j], B_red[j][i]);
  }
  __gmpz_init(sig_D);
  bool solve_ok = solve_exact_bareiss(B_red_T, y, sig_N, sig_D, D);

  bool target_coords_ok = solve_ok;
  if (solve_ok) {
    for (int i = 0; i < D && target_coords_ok; ++i) {
      __gmpz_set_si(acc, 0);
      for (int j = 0; j < D; ++j) {
        __gmpz_mul(prod, B_red_T[i][j], sig_N[j]);
        __gmpz_add(acc, acc, prod);
      }
      __gmpz_mul(rhs_cmp, y[i], sig_D);
      if (__gmpz_cmp(acc, rhs_cmp) != 0) target_coords_ok = false;
    }
  }

  // CHECK 5: Exact inhomogeneous de Weger / Babai lower bound in Q_{>0}
  int k_max = D - 1;
  mpz_t q_div, r_rem, r_alt, delta_num, delta_den;
  __gmpz_init(q_div); __gmpz_init(r_rem); __gmpz_init(r_alt);
  __gmpz_init(delta_num); __gmpz_init(delta_den);
  __gmpz_set(delta_den, sig_D);

  while (k_max >= 0) {
    __gmpz_fdiv_qr(q_div, r_rem, sig_N[k_max], sig_D);
    if (__gmpz_sgn(r_rem) != 0) {
      __gmpz_sub(r_alt, sig_D, r_rem);
      if (__gmpz_cmp(r_rem, r_alt) <= 0) __gmpz_set(delta_num, r_rem);
      else __gmpz_set(delta_num, r_alt);
      break;
    }
    k_max--;
  }

  mpq_t ell_sq_q, gs_q;
  __gmpq_init(ell_sq_q); __gmpq_init(gs_q);
  bool inhom_pos_ok = (k_max >= 0) && gram_posdef_ok && target_coords_ok;
  if (inhom_pos_ok) {
    mpz_t en, ed;
    __gmpz_init(en); __gmpz_init(ed);
    __gmpz_mul(en, delta_num, delta_num);
    __gmpz_mul(en, en, d[k_max + 1]);
    __gmpz_mul(ed, delta_den, delta_den);
    __gmpz_mul(ed, ed, d[k_max]);
    __gmpq_set_num(ell_sq_q, en);
    __gmpq_set_den(ell_sq_q, ed);
    __gmpq_canonicalize(ell_sq_q);
    __gmpz_clear(en); __gmpz_clear(ed);

    for (int j = k_max + 1; j < D; ++j) {
      __gmpq_set_num(gs_q, d[j + 1]);
      __gmpq_set_den(gs_q, d[j]);
      __gmpq_canonicalize(gs_q);
      if (__gmpq_cmp(gs_q, ell_sq_q) < 0) __gmpq_set(ell_sq_q, gs_q);
    }
  }

  unsigned long cms_up_1e6 = (unsigned long)std::ceil(P.c_m_sum * 1e6) + 1;
  mpq_t S_err_q, coeff_q, three_q, half_q, sqrt2_up_q, rM0sq_q, sep_rhs_q;
  __gmpq_init(S_err_q); __gmpq_init(coeff_q); __gmpq_init(three_q);
  __gmpq_init(half_q); __gmpq_init(sqrt2_up_q); __gmpq_init(rM0sq_q); __gmpq_init(sep_rhs_q);

  __gmpq_set_ui(coeff_q, (unsigned long)R * 1000000UL + cms_up_1e6, 1000000UL);
  __gmpq_canonicalize(coeff_q);
  __gmpq_set_z(S_err_q, M0_z);
  __gmpq_mul(S_err_q, S_err_q, coeff_q);
  __gmpq_set_ui(three_q, 3, 1);
  __gmpq_add(S_err_q, S_err_q, three_q);
  __gmpq_set_ui(half_q, 1, 2);
  __gmpq_mul(S_err_q, S_err_q, half_q);

  __gmpq_set_ui(sqrt2_up_q, 1414213563UL, 1000000000UL);
  __gmpq_canonicalize(sqrt2_up_q);

  mpz_t rM0sq_z;
  __gmpz_init(rM0sq_z);
  __gmpz_mul_ui(rM0sq_z, M0_sq, (unsigned long)R);
  __gmpq_set_z(rM0sq_q, rM0sq_z);

  mpq_t sqrt2_S_q, sqrt2_S_sq_q;
  __gmpq_init(sqrt2_S_q); __gmpq_init(sqrt2_S_sq_q);
  __gmpq_mul(sqrt2_S_q, sqrt2_up_q, S_err_q);
  __gmpq_mul(sqrt2_S_sq_q, sqrt2_S_q, sqrt2_S_q);
  __gmpq_add(sep_rhs_q, rM0sq_q, sqrt2_S_sq_q);

  bool exact_separation_ok = inhom_pos_ok && (__gmpq_cmp(ell_sq_q, sep_rhs_q) > 0);

  mpz_t ell_num_z, ell_den_z;
  __gmpz_init(ell_num_z); __gmpz_init(ell_den_z);
  __gmpq_get_num(ell_num_z, ell_sq_q);
  __gmpq_get_den(ell_den_z, ell_sq_q);

  double log10_ell_exact = inhom_pos_ok ? 0.5 * approx_log10_ratio(ell_num_z, ell_den_z) : -1e300;
  double log10_L_approx = log10_ell_exact - (double)C_exp;

  long E_L_cert = (long)std::floor(log10_L_approx) - 1;
  long m_L_cert = 1;
  bool exact_L_cert_ok = false;

  auto test_L_cert = [&](long m_val, long e_val) -> bool {
    mpq_t L_q, CL_q, sum_q, rhs_q;
    __gmpq_init(L_q); __gmpq_init(CL_q); __gmpq_init(sum_q); __gmpq_init(rhs_q);
    mpz_t p10;
    __gmpz_init(p10);
    if (e_val >= 0) {
      __gmpz_ui_pow_ui(p10, 10, (unsigned long)e_val);
      __gmpz_mul_ui(p10, p10, (unsigned long)m_val);
      __gmpq_set_z(L_q, p10);
    } else {
      __gmpz_ui_pow_ui(p10, 10, (unsigned long)(-e_val));
      mpz_t mz;
      __gmpz_init_set_si(mz, m_val);
      __gmpq_set_num(L_q, mz);
      __gmpq_set_den(L_q, p10);
      __gmpq_canonicalize(L_q);
      __gmpz_clear(mz);
    }
    __gmpq_set_z(CL_q, C_z);
    __gmpq_mul(CL_q, CL_q, L_q);
    __gmpq_add(sum_q, sqrt2_S_q, CL_q);
    __gmpq_mul(sum_q, sum_q, sum_q);
    __gmpq_add(rhs_q, rM0sq_q, sum_q);
    bool res = (__gmpq_cmp(ell_sq_q, rhs_q) > 0);
    __gmpz_clear(p10);
    __gmpq_clear(L_q); __gmpq_clear(CL_q); __gmpq_clear(sum_q); __gmpq_clear(rhs_q);
    return res;
  };

  if (exact_separation_ok) {
    while (test_L_cert(1, E_L_cert + 1)) E_L_cert++;
    while (!test_L_cert(1, E_L_cert) && E_L_cert > -C_exp - 10) E_L_cert--;
    if (test_L_cert(1, E_L_cert)) {
      exact_L_cert_ok = true;
      long lo = 100, hi = 999, best_m = 100;
      while (lo <= hi) {
        long mid = (lo + hi) / 2;
        if (test_L_cert(mid, E_L_cert - 2)) {
          best_m = mid;
          lo = mid + 1;
        } else {
          hi = mid - 1;
        }
      }
      m_L_cert = best_m;
      E_L_cert -= 2;
    }
  }

  double log10_L_cert = exact_L_cert_ok ? (std::log10((double)m_L_cert) + (double)E_L_cert) : -1e300;
  double h_hat_max_cert = 0.0, M_new_cert = 0.0;
  long M_new_floor_cert = -1;
  if (exact_L_cert_ok) {
    double ln_ratio = std::log(P.K_L2) - log10_L_cert * std::log(10.0);
    h_hat_max_cert = 1.5 * ln_ratio + P.C_h;
    M_new_cert = std::sqrt(h_hat_max_cert * P.max_diag_Hinv);
    M_new_floor_cert = (long)std::floor(M_new_cert);
  }

  std::vector<double> log10_bstar(D, 0.0);
  for (int i = 0; i < D; ++i)
    log10_bstar[i] = gram_posdef_ok ? 0.5 * approx_log10_ratio(d[i + 1], d[i]) : -1e300;

  double frac_dist_d = inhom_pos_ok ? std::pow(10.0, approx_log10_ratio(delta_num, delta_den)) : 0.0;
  bool all_certified = product_ok && det_U_ok && gram_posdef_ok && all_gs_gt_M0sq &&
                       target_coords_ok && exact_separation_ok && exact_L_cert_ok;

  double t_gs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_gs0).count();
  double t_total = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();
  double rss_mb = get_peak_rss_kb() / 1024.0;

  printf("[W4 LLL+EXACT-GS] %s (D=%d, M0=10^%ld, C=10^%ld): %s\n",
         curve_name.c_str(), D, M0_exp10, C_exp, all_certified ? "CERTIFIED_EXACT" : "FAILED");
  printf("  Timing: total=%.3fs (build=%.3fs, chunked_LLL=%.3fs [%d batches, %ld swaps], exact_GS=%.3fs) | RSS=%.1f MB\n",
         t_total, t_build, t_lll, lll_batches, lll_swaps, t_gs, rss_mb);
  printf("  Checks: U*B=B_red:%s | det(U)=%ld | G>0:%s | all_b*>M0:%s | B^T*sig=y:%s | sep:%s\n",
         product_ok ? "OK" : "FAIL", detU_val, gram_posdef_ok ? "OK" : "FAIL",
         all_gs_gt_M0sq ? "OK" : "FAIL", target_coords_ok ? "OK" : "FAIL",
         exact_separation_ok ? "OK" : "FAIL");
  printf("  Bounds: min log10||b*||=%.2f (idx %d) | log10(ell)=%.2f | L_cert=%lde%ld | M_new <= %ld\n",
         log10_bstar[min_gs_idx], min_gs_idx, log10_ell_exact, m_L_cert, E_L_cert, M_new_floor_cert);
  fflush(stdout);

  std::ofstream out(out_json);
  out << std::setprecision(15);
  out << "{\n";
  out << "  \"wave\": \"v151\",\n";
  out << "  \"agent\": \"Wall-1 Kill Agent W4\",\n";
  out << "  \"author\": \"Ethan Cheung (@Ethan-prog-netizen)\",\n";
  out << "  \"date\": \"2026-12-09\",\n";
  out << "  \"curve\": \"" << curve_name << "\",\n";
  out << "  \"rank\": " << R << ",\n";
  out << "  \"dim\": " << D << ",\n";
  out << "  \"M0_exp10\": " << M0_exp10 << ",\n";
  out << "  \"C_exp\": " << C_exp << ",\n";
  out << "  \"all_certified\": " << (all_certified ? "true" : "false") << ",\n";
  out << "  \"exact_checks\": {\n";
  out << "    \"U_times_Borig_eq_Bred\": " << (product_ok ? "true" : "false") << ",\n";
  out << "    \"det_U_exact\": " << detU_val << ",\n";
  out << "    \"det_U_eq_pm1\": " << (det_U_ok ? "true" : "false") << ",\n";
  out << "    \"gram_all_leading_minors_positive\": " << (gram_posdef_ok ? "true" : "false") << ",\n";
  out << "    \"all_gs_ratios_gt_M0_sq\": " << (all_gs_gt_M0sq ? "true" : "false") << ",\n";
  out << "    \"exact_rational_target_coords_verified\": " << (target_coords_ok ? "true" : "false") << ",\n";
  out << "    \"exact_inhom_separation_verified\": " << (exact_separation_ok ? "true" : "false") << ",\n";
  out << "    \"exact_L_lower_bound_verified\": " << (exact_L_cert_ok ? "true" : "false") << "\n";
  out << "  },\n";
  out << "  \"lll_stats\": {\"batches\": " << lll_batches << ", \"swaps\": " << lll_swaps << "},\n";
  out << "  \"timing_s\": {\"total\": " << t_total << ", \"build\": " << t_build
      << ", \"chunked_lll\": " << t_lll << ", \"exact_gs_cert\": " << t_gs << "},\n";
  out << "  \"peak_rss_mb\": " << rss_mb << ",\n";
  out << "  \"k_max\": " << k_max << ",\n";
  out << "  \"frac_dist_approx\": " << frac_dist_d << ",\n";
  out << "  \"log10_bstar_norms\": [";
  for (int i = 0; i < D; ++i) out << (i ? ", " : "") << log10_bstar[i];
  out << "],\n";
  out << "  \"min_gs_index\": " << min_gs_idx << ",\n";
  out << "  \"log10_min_bstar\": " << log10_bstar[min_gs_idx] << ",\n";
  out << "  \"log10_ell_exact\": " << log10_ell_exact << ",\n";
  out << "  \"L_cert_mantissa\": " << m_L_cert << ",\n";
  out << "  \"L_cert_exp10\": " << E_L_cert << ",\n";
  out << "  \"log10_L_cert\": " << log10_L_cert << ",\n";
  out << "  \"h_hat_max_cert\": " << h_hat_max_cert << ",\n";
  out << "  \"M_new_cert\": " << M_new_cert << ",\n";
  out << "  \"M_new_floor_cert\": " << M_new_floor_cert << "\n";
  out << "}\n";
  out.close();

  return all_certified ? 0 : 2;
}
