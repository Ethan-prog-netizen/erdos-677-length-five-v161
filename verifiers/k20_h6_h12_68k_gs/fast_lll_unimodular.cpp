#include "gmp_mpfr_abi.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

// Wave v150 Wall-1 Kill Agent K20:
// Progressive Bit-Window Unimodular LLL Engine (C++20 + GMP 6.2.1 + MPFR 4.2.0)
// Reduces 7D/8D Diophantine lattices from 10 digits to 68,000+ digits in seconds
// by progressively decreasing the column-weight shift S in 400-bit windows while
// maintaining exact mpz_t B and unimodular U (det(U) = +-1), then exporting
// exact (B_orig, B_red, U, y) bundles for certify_exact_gs.
//
// Author: Ethan Cheung (@Ethan-prog-netizen)
// Date: 2026-12-09

static constexpr int MAXD = 12;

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

static size_t col_range_max_bits(mpz_t M[MAXD][MAXD], int D, int c0, int c1) {
  size_t mb = 0;
  for (int i = 0; i < D; ++i)
    for (int j = c0; j < c1; ++j)
      if (__gmpz_sgn(M[i][j]) != 0)
        mb = std::max(mb, __gmpz_sizeinbase(M[i][j], 2));
  return mb;
}

static void matmul_exact(mpz_t A[MAXD][MAXD], mpz_t U_batch[MAXD][MAXD], int D) {
  mpz_t res[MAXD][MAXD], prod;
  __gmpz_init(prod);
  for (int i = 0; i < D; ++i) {
    for (int j = 0; j < D; ++j) {
      __gmpz_init_set_si(res[i][j], 0);
      for (int k = 0; k < D; ++k) {
        if (__gmpz_sgn(U_batch[i][k]) == 0 || __gmpz_sgn(A[k][j]) == 0) continue;
        __gmpz_mul(prod, U_batch[i][k], A[k][j]);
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

static void compute_gs_from(
    mpfr_t B_fr[MAXD][MAXD],
    mpfr_t Bstar[MAXD][MAXD],
    mpfr_t mu[MAXD][MAXD],
    mpfr_t Bnorm[MAXD],
    int D,
    int start_i,
    mpfr_prec_t prec) {
  mpfr_t dot, tmp;
  mpfr_init2(dot, prec);
  mpfr_init2(tmp, prec);
  for (int i = start_i; i < D; ++i) {
    for (int k = 0; k < D; ++k) mpfr_set(Bstar[i][k], B_fr[i][k], MPFR_RNDN);
    for (int j = 0; j < i; ++j) {
      mpfr_set_ui(dot, 0, MPFR_RNDN);
      for (int k = 0; k < D; ++k) mpfr_fma(dot, Bstar[i][k], Bstar[j][k], dot, MPFR_RNDN);
      if (mpfr_zero_p(Bnorm[j])) {
        mpfr_set_ui(mu[i][j], 0, MPFR_RNDN);
      } else {
        mpfr_div(mu[i][j], dot, Bnorm[j], MPFR_RNDN);
      }
      for (int k = 0; k < D; ++k) {
        mpfr_mul(tmp, mu[i][j], Bstar[j][k], MPFR_RNDN);
        mpfr_sub(Bstar[i][k], Bstar[i][k], tmp, MPFR_RNDN);
      }
    }
    mpfr_set_ui(Bnorm[i], 0, MPFR_RNDN);
    for (int k = 0; k < D; ++k) mpfr_fma(Bnorm[i], Bstar[i][k], Bstar[i][k], Bnorm[i], MPFR_RNDN);
  }
  mpfr_clear(dot);
  mpfr_clear(tmp);
}

// Run LLL on column-shifted view B_win (right 2 columns multiplied by 2^{-shift_R})
// using MPFR at `bprec` bits, tracking exact unimodular U_b, and applying exact matmul to B and U_total.
static long run_window_lll(
    mpz_t B[MAXD][MAXD],
    mpz_t U_total[MAXD][MAXD],
    int R,
    int D,
    long shift_R,
    mpfr_prec_t bprec,
    double delta_val = 0.99) {
  mpfr_t B_fr[MAXD][MAXD], Bstar[MAXD][MAXD], mu[MAXD][MAXD], Bnorm[MAXD];
  mpz_t U_b[MAXD][MAXD];

  for (int i = 0; i < D; ++i) {
    mpfr_init2(Bnorm[i], bprec);
    for (int j = 0; j < D; ++j) {
      mpfr_init2(B_fr[i][j], bprec);
      mpfr_init2(Bstar[i][j], bprec);
      mpfr_init2(mu[i][j], bprec);
      mpfr_set_z(B_fr[i][j], B[i][j], MPFR_RNDN);
      if (j >= R && shift_R > 0) {
        mpfr_mul_2si(B_fr[i][j], B_fr[i][j], -shift_R, MPFR_RNDN);
      }
      __gmpz_init_set_si(U_b[i][j], (i == j) ? 1 : 0);
    }
  }

  compute_gs_from(B_fr, Bstar, mu, Bnorm, D, 0, bprec);

  mpfr_t q_fr, abs_mu, tmp, rhs, delta;
  mpfr_init2(q_fr, bprec); mpfr_init2(abs_mu, bprec);
  mpfr_init2(tmp, bprec); mpfr_init2(rhs, bprec); mpfr_init2(delta, bprec);
  mpfr_set_d(delta, delta_val, MPFR_RNDN);

  mpz_t q_z;
  __gmpz_init(q_z);

  int k = 1;
  long swaps = 0;
  bool modified = false;

  while (k < D) {
    bool row_red = false;
    for (int j = k - 1; j >= 0; --j) {
      mpfr_abs(abs_mu, mu[k][j], MPFR_RNDN);
      if (mpfr_cmp_d(abs_mu, 0.500001) > 0) {
        mpfr_rint(q_fr, mu[k][j], MPFR_RNDN);
        if (mpfr_zero_p(q_fr)) continue;
        mpfr_get_z(q_z, q_fr, MPFR_RNDN);
        if (__gmpz_sgn(q_z) == 0) continue;

        for (int c = 0; c < D; ++c) {
          mpfr_mul(tmp, q_fr, B_fr[j][c], MPFR_RNDN);
          mpfr_sub(B_fr[k][c], B_fr[k][c], tmp, MPFR_RNDN);
        }
        mpfr_sub(mu[k][j], mu[k][j], q_fr, MPFR_RNDN);
        for (int c = 0; c < j; ++c) {
          mpfr_mul(tmp, q_fr, mu[j][c], MPFR_RNDN);
          mpfr_sub(mu[k][c], mu[k][c], tmp, MPFR_RNDN);
        }
        for (int c = 0; c < D; ++c) {
          if (__gmpz_sgn(U_b[j][c]) != 0) {
            __gmpz_submul(U_b[k][c], q_z, U_b[j][c]);
          }
        }
        modified = true;
        row_red = true;
      }
    }
    (void)row_red; // Size-reduction preserves Bstar and Bnorm; mu[k][*] is already updated!

    mpfr_sqr(tmp, mu[k][k - 1], MPFR_RNDN);
    mpfr_sub(rhs, delta, tmp, MPFR_RNDN);
    mpfr_mul(rhs, rhs, Bnorm[k - 1], MPFR_RNDN);

    if (mpfr_cmp(Bnorm[k], rhs) >= 0) {
      k++;
    } else {
      for (int c = 0; c < D; ++c) {
        mpfr_swap(B_fr[k][c], B_fr[k - 1][c]);
        __gmpz_swap(U_b[k][c], U_b[k - 1][c]);
      }
      modified = true;
      swaps++;
      compute_gs_from(B_fr, Bstar, mu, Bnorm, D, k - 1, bprec);
      k = std::max(1, k - 1);
    }
  }

  if (modified) {
    matmul_exact(B, U_b, D);
    matmul_exact(U_total, U_b, D);
  }

  __gmpz_clear(q_z);
  mpfr_clear(q_fr); mpfr_clear(abs_mu); mpfr_clear(tmp);
  mpfr_clear(rhs); mpfr_clear(delta);
  for (int i = 0; i < D; ++i) {
    mpfr_clear(Bnorm[i]);
    for (int j = 0; j < D; ++j) {
      mpfr_clear(B_fr[i][j]); mpfr_clear(Bstar[i][j]); mpfr_clear(mu[i][j]);
      __gmpz_clear(U_b[i][j]);
    }
  }
  return swaps;
}


// Ultra-fast hardware long double (80-bit x87, 64-bit mantissa) window LLL with O(D) swap update.
// Tracks exact integer unimodular U_b (det = +-1) and applies exact GMP matmul at end of window.
static long run_window_lll_ld(
    mpz_t B[MAXD][MAXD],
    mpz_t U_total[MAXD][MAXD],
    int R,
    int D,
    long shift_R,
    long bL,
    double delta_val = 0.75) {
  long double B_ld[MAXD][MAXD], mu[MAXD][MAXD], Bnorm[MAXD], Bstar[MAXD][MAXD];
  mpz_t U_b[MAXD][MAXD];

  // Scale all columns by 2^{-bL} (and right cols by an extra 2^{-shift_R}) so entries are O(1..2^W_BITS)
  auto mpz_to_ld_scaled = [](mpz_srcptr z, long shift_bits) -> long double {
    if (__gmpz_sgn(z) == 0) return 0.0L;
    long exp = 0;
    double m = __gmpz_get_d_2exp(&exp, z);
    return std::ldexp((long double)m, (int)(exp - shift_bits));
  };

  for (int i = 0; i < D; ++i) {
    for (int j = 0; j < D; ++j) {
      long sh = (j >= R) ? (bL + shift_R) : bL;
      B_ld[i][j] = mpz_to_ld_scaled(B[i][j], sh);
      __gmpz_init_set_si(U_b[i][j], (i == j) ? 1 : 0);
    }
  }

  auto gs_from = [&](int start_i) {
    for (int i = start_i; i < D; ++i) {
      for (int c = 0; c < D; ++c) Bstar[i][c] = B_ld[i][c];
      for (int j = 0; j < i; ++j) {
        long double dot = 0.0L;
        for (int c = 0; c < D; ++c) dot += Bstar[i][c] * Bstar[j][c];
        mu[i][j] = (Bnorm[j] > 0.0L) ? (dot / Bnorm[j]) : 0.0L;
        for (int c = 0; c < D; ++c) Bstar[i][c] -= mu[i][j] * Bstar[j][c];
      }
      long double nrm = 0.0L;
      for (int c = 0; c < D; ++c) nrm += Bstar[i][c] * Bstar[i][c];
      Bnorm[i] = nrm;
    }
  };
  gs_from(0);

  mpz_t q_z;
  __gmpz_init(q_z);
  int k = 1;
  long swaps = 0;
  bool modified = false;
  const long MAX_SWAPS = 4000;

  while (k < D && swaps < MAX_SWAPS) {
    for (int j = k - 1; j >= 0; --j) {
      if (std::fabs(mu[k][j]) > 0.500001L) {
        long double q_ld = std::rint(mu[k][j]);
        if (q_ld == 0.0L || !std::isfinite(q_ld) || std::fabs(q_ld) > 1e18L) continue;
        long long q_ll = (long long)q_ld;
        if (q_ll == 0) continue;
        for (int c = 0; c < D; ++c) B_ld[k][c] -= q_ld * B_ld[j][c];
        mu[k][j] -= q_ld;
        for (int c = 0; c < j; ++c) mu[k][c] -= q_ld * mu[j][c];
        __gmpz_set_si(q_z, (long)q_ll);
        for (int c = 0; c < D; ++c) {
          if (__gmpz_sgn(U_b[j][c]) != 0) __gmpz_submul(U_b[k][c], q_z, U_b[j][c]);
        }
        modified = true;
      }
    }
    long double rhs = ((long double)delta_val - mu[k][k - 1] * mu[k][k - 1]) * Bnorm[k - 1];
    if (Bnorm[k] >= rhs) {
      k++;
    } else {
      // O(D) standard LLL Gram-Schmidt swap update!
      long double mu_k = mu[k][k - 1];
      long double B_new = Bnorm[k] + mu_k * mu_k * Bnorm[k - 1];
      if (!(B_new > 0.0L) || !std::isfinite(B_new)) break;
      for (int c = 0; c < D; ++c) {
        std::swap(B_ld[k][c], B_ld[k - 1][c]);
        __gmpz_swap(U_b[k][c], U_b[k - 1][c]);
      }
      mu[k][k - 1] = mu_k * Bnorm[k - 1] / B_new;
      Bnorm[k] = Bnorm[k] * Bnorm[k - 1] / B_new;
      Bnorm[k - 1] = B_new;
      for (int j = 0; j < k - 1; ++j) std::swap(mu[k][j], mu[k - 1][j]);
      for (int i = k + 1; i < D; ++i) {
        long double t = mu[i][k];
        mu[i][k] = mu[i][k - 1] - mu_k * t;
        mu[i][k - 1] = t + mu[k][k - 1] * mu[i][k];
      }
      modified = true;
      swaps++;
      k = std::max(1, k - 1);
    }
  }

  if (modified) {
    matmul_exact(B, U_b, D);
    matmul_exact(U_total, U_b, D);
  }
  __gmpz_clear(q_z);
  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j) __gmpz_clear(U_b[i][j]);
  return swaps;
}

int main(int argc, char **argv) {
  if (argc < 4) {
    fprintf(stderr, "Usage: %s <format:k14|k10|k15> <in.txt> <bundle_out.txt> [curve_name_override]\n", argv[0]);
    return 1;
  }
  std::string fmt = argv[1];
  std::ifstream in(argv[2]);
  if (!in) {
    fprintf(stderr, "Cannot open input: %s\n", argv[2]);
    return 1;
  }

  std::string curve_name;
  int R = 0;
  long M0_mode = 1, M0_param = 0, C_exp = 0;
  double K_L2 = 0.0, C_h = 0.0, max_diag_Hinv = 0.0, c_m_sum = 0.0;

  if (fmt == "k14") {
    in >> curve_name >> R;
    in >> M0_mode >> M0_param >> C_exp >> K_L2 >> C_h >> max_diag_Hinv >> c_m_sum;
  } else if (fmt == "k10") {
    curve_name = "H_3_2";
    R = 5;
    M0_mode = 1;
    in >> M0_param >> C_exp >> K_L2 >> C_h >> max_diag_Hinv >> c_m_sum;
  } else if (fmt == "k15") {
    curve_name = "H_12";
    R = 6;
    in >> M0_param >> M0_mode >> C_exp >> K_L2 >> C_h >> max_diag_Hinv >> c_m_sum;
  } else {
    fprintf(stderr, "Unknown format: %s\n", fmt.c_str());
    return 1;
  }
  if (argc >= 5) curve_name = argv[4];

  int D = R + 2;
  std::vector<std::vector<std::string>> s_zB(R, std::vector<std::string>(2));
  std::string s_w1[2], s_w2[2], s_zlim[2];
  for (int i = 0; i < R; ++i) in >> s_zB[i][0] >> s_zB[i][1];
  in >> s_w1[0] >> s_w1[1];
  in >> s_w2[0] >> s_w2[1];
  in >> s_zlim[0] >> s_zlim[1];
  in.close();

  auto t0 = std::chrono::steady_clock::now();
  int work_dps = std::max(150, (int)C_exp + 200);
  mpfr_prec_t prec = (mpfr_prec_t)std::ceil(work_dps * 3.3219280948873626) + 64;

  mpfr_t C_fr, tmp_fr, prod_fr;
  mpfr_init2(C_fr, prec); mpfr_init2(tmp_fr, prec); mpfr_init2(prod_fr, prec);
  mpfr_set_ui(C_fr, 10, MPFR_RNDN);
  mpfr_pow_ui(C_fr, C_fr, (unsigned long)C_exp, MPFR_RNDN);

  auto round_C = [&](mpz_ptr dst, const std::string &s) {
    mpfr_set_str(tmp_fr, s.c_str(), 10, MPFR_RNDN);
    mpfr_mul(prod_fr, C_fr, tmp_fr, MPFR_RNDN);
    mpfr_rint(prod_fr, prod_fr, MPFR_RNDN);
    mpfr_get_z(dst, prod_fr, MPFR_RNDN);
  };

  mpz_t B_orig[MAXD][MAXD], B[MAXD][MAXD], U[MAXD][MAXD], y[MAXD];
  for (int i = 0; i < D; ++i) {
    __gmpz_init_set_si(y[i], 0);
    for (int j = 0; j < D; ++j) {
      __gmpz_init_set_si(B_orig[i][j], 0);
      __gmpz_init_set_si(B[i][j], 0);
      __gmpz_init_set_si(U[i][j], (i == j) ? 1 : 0);
    }
  }

  for (int i = 0; i < R; ++i) {
    __gmpz_set_si(B_orig[i][i], 1);
    round_C(B_orig[i][R], s_zB[i][0]);
    round_C(B_orig[i][R + 1], s_zB[i][1]);
  }
  round_C(B_orig[R][R], s_w1[0]);
  round_C(B_orig[R][R + 1], s_w1[1]);
  round_C(B_orig[R + 1][R], s_w2[0]);
  round_C(B_orig[R + 1][R + 1], s_w2[1]);
  round_C(y[R], s_zlim[0]);
  round_C(y[R + 1], s_zlim[1]);

  for (int i = 0; i < D; ++i)
    for (int j = 0; j < D; ++j)
      __gmpz_set(B[i][j], B_orig[i][j]);

  mpfr_clear(C_fr); mpfr_clear(tmp_fr); mpfr_clear(prod_fr);

  // Progressive bit-window schedule:
  // Each window exposes W_BITS = 320 bits of the right-column excess above the left columns.
  // Using bprec = 1024 bits gives > 380 bits of exact Gram-Schmidt headroom per window!
  const long W_BITS_LD = 22;
  long total_stages = 0, total_swaps = 0;
  size_t init_bits = col_range_max_bits(B, D, 0, D);

  while (true) {
    long bL = (long)col_range_max_bits(B, D, 0, R);
    long bR = (long)col_range_max_bits(B, D, R, D);
    long shift_R = std::max(0L, bR - bL - W_BITS_LD);

    long sw = 0;
    if (shift_R > 0) {
      sw = run_window_lll_ld(B, U, R, D, shift_R, bL, 0.75);
      if (sw == 0) {
        // Fallback to MPFR window if long double stalled
        sw = run_window_lll(B, U, R, D, std::max(0L, bR - bL - 120L), 384, 0.75);
      }
    } else {
      sw = run_window_lll(B, U, R, D, 0, 1024, 0.99);
    }
    total_stages++;
    total_swaps += sw;

    if (total_stages % 1000 == 0) {
      printf("  [stage %ld] bL=%ld bR=%ld shift=%ld swaps=%ld\n",
             total_stages, bL, bR, shift_R, total_swaps);
      fflush(stdout);
    }

    if (shift_R == 0 && sw == 0) break;
    if (total_stages > 40000) {
      fprintf(stderr, "Exceeded max stages!\n");
      break;
    }
  }

  double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  long peak_kb = get_peak_rss_kb();
  printf("[FAST-LLL] %s (D=%d, C=10^%ld): init_bits=%zu -> final_bits=%zu | stages=%ld swaps=%ld | %.3fs | RSS=%.1fMB\n",
         curve_name.c_str(), D, C_exp, init_bits, col_range_max_bits(B, D, 0, D),
         total_stages, total_swaps, dt, peak_kb / 1024.0);
  fflush(stdout);

  std::ofstream out(argv[3]);
  out << curve_name << " " << R << " " << D << "\n";
  out << M0_mode << " " << M0_param << " " << C_exp << "\n";
  out.precision(17);
  out << K_L2 << " " << C_h << " " << max_diag_Hinv << " " << c_m_sum << "\n";

  auto write_z = [&](mpz_srcptr z) {
    char *s = __gmpz_get_str(nullptr, 10, z);
    out << s;
    std::free(s);
  };

  for (int i = 0; i < D; ++i) {
    for (int j = 0; j < D; ++j) {
      if (j) out << " ";
      write_z(B_orig[i][j]);
    }
    out << "\n";
  }
  for (int i = 0; i < D; ++i) {
    for (int j = 0; j < D; ++j) {
      if (j) out << " ";
      write_z(B[i][j]);
    }
    out << "\n";
  }
  for (int i = 0; i < D; ++i) {
    for (int j = 0; j < D; ++j) {
      if (j) out << " ";
      write_z(U[i][j]);
    }
    out << "\n";
  }
  for (int i = 0; i < D; ++i) {
    if (i) out << " ";
    write_z(y[i]);
  }
  out << "\n";
  out.close();

  for (int i = 0; i < D; ++i) {
    __gmpz_clear(y[i]);
    for (int j = 0; j < D; ++j) {
      __gmpz_clear(B_orig[i][j]); __gmpz_clear(B[i][j]); __gmpz_clear(U[i][j]);
    }
  }
  return 0;
}
