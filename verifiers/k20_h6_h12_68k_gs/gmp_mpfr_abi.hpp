#pragma once
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

// Direct x86_64 Linux ABI declarations for pre-installed
// libgmp.so.10 (6.2.1), libmpfr.so.6 (4.2.0), libmpc.so.3 (1.3.1).
// Includes exact mpz_t AND mpq_t for zero-floating-point Gram-Schmidt certification,
// plus MPFR/MPC (including mpc_log) for 68,000-digit Richelot AGM + Abel-Jacobi descent.
//
// Author: Ethan Cheung (@Ethan-prog-netizen)
// Date: 2026-12-09

extern "C" {

typedef unsigned long mp_limb_t;
typedef long mp_size_t;
typedef unsigned long mp_bitcnt_t;

typedef struct {
  int _mp_alloc;
  int _mp_size;
  mp_limb_t *_mp_d;
} __mpz_struct;
typedef __mpz_struct mpz_t[1];
typedef __mpz_struct *mpz_ptr;
typedef const __mpz_struct *mpz_srcptr;

typedef struct {
  __mpz_struct _mp_num;
  __mpz_struct _mp_den;
} __mpq_struct;
typedef __mpq_struct mpq_t[1];
typedef __mpq_struct *mpq_ptr;
typedef const __mpq_struct *mpq_srcptr;

typedef long mpfr_prec_t;
typedef int mpfr_sign_t;
typedef long mpfr_exp_t;
typedef struct {
  mpfr_prec_t _mpfr_prec;
  mpfr_sign_t _mpfr_sign;
  mpfr_exp_t  _mpfr_exp;
  mp_limb_t  *_mpfr_d;
} __mpfr_struct;
typedef __mpfr_struct mpfr_t[1];
typedef __mpfr_struct *mpfr_ptr;
typedef const __mpfr_struct *mpfr_srcptr;
typedef int mpfr_rnd_t;
static const mpfr_rnd_t MPFR_RNDN = 0;

typedef struct {
  mpfr_t re;
  mpfr_t im;
} __mpc_struct;
typedef __mpc_struct mpc_t[1];
typedef __mpc_struct *mpc_ptr;
typedef const __mpc_struct *mpc_srcptr;
typedef int mpc_rnd_t;
static const mpc_rnd_t MPC_RNDNN = 0;

// --- GMP mpz functions ---
void __gmpz_init(mpz_ptr);
void __gmpz_init_set(mpz_ptr, mpz_srcptr);
void __gmpz_init_set_si(mpz_ptr, long);
void __gmpz_clear(mpz_ptr);
void __gmpz_set(mpz_ptr, mpz_srcptr);
void __gmpz_set_si(mpz_ptr, long);
double __gmpz_get_d_2exp(long *, mpz_srcptr);
void __gmpz_set_ui(mpz_ptr, unsigned long);
int  __gmpz_set_str(mpz_ptr, const char *, int);
void __gmpz_swap(mpz_ptr, mpz_ptr);
void __gmpz_add(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_add_ui(mpz_ptr, mpz_srcptr, unsigned long);
void __gmpz_sub(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_mul(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_mul_si(mpz_ptr, mpz_srcptr, long);
void __gmpz_mul_ui(mpz_ptr, mpz_srcptr, unsigned long);
void __gmpz_mul_2exp(mpz_ptr, mpz_srcptr, mp_bitcnt_t);
void __gmpz_submul(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_addmul(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_divexact(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_fdiv_qr(mpz_ptr, mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_tdiv_q(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_tdiv_q_2exp(mpz_ptr, mpz_srcptr, mp_bitcnt_t);
void __gmpz_gcd(mpz_ptr, mpz_srcptr, mpz_srcptr);
void __gmpz_neg(mpz_ptr, mpz_srcptr);
void __gmpz_abs(mpz_ptr, mpz_srcptr);
int  __gmpz_cmp(mpz_srcptr, mpz_srcptr);
int  __gmpz_cmp_si(mpz_srcptr, long);
int  __gmpz_cmp_ui(mpz_srcptr, unsigned long);
static inline int __gmpz_sgn(mpz_srcptr z) { return z->_mp_size < 0 ? -1 : (z->_mp_size > 0 ? 1 : 0); }
size_t __gmpz_sizeinbase(mpz_srcptr, int);
void __gmpz_ui_pow_ui(mpz_ptr, unsigned long, unsigned long);
char* __gmpz_get_str(char *, int, mpz_srcptr);
int  __gmp_snprintf(char *, size_t, const char *, ...);

// --- GMP mpq functions ---
void __gmpq_init(mpq_ptr);
void __gmpq_clear(mpq_ptr);
void __gmpq_canonicalize(mpq_ptr);
void __gmpq_set(mpq_ptr, mpq_srcptr);
void __gmpq_set_z(mpq_ptr, mpz_srcptr);
void __gmpq_set_si(mpq_ptr, long, unsigned long);
void __gmpq_set_ui(mpq_ptr, unsigned long, unsigned long);
void __gmpq_set_num(mpq_ptr, mpz_srcptr);
void __gmpq_set_den(mpq_ptr, mpz_srcptr);
void __gmpq_get_num(mpz_ptr, mpq_srcptr);
void __gmpq_get_den(mpz_ptr, mpq_srcptr);
void __gmpq_add(mpq_ptr, mpq_srcptr, mpq_srcptr);
void __gmpq_sub(mpq_ptr, mpq_srcptr, mpq_srcptr);
void __gmpq_mul(mpq_ptr, mpq_srcptr, mpq_srcptr);
void __gmpq_div(mpq_ptr, mpq_srcptr, mpq_srcptr);
void __gmpq_neg(mpq_ptr, mpq_srcptr);
void __gmpq_abs(mpq_ptr, mpq_srcptr);
int  __gmpq_cmp(mpq_srcptr, mpq_srcptr);
int  __gmpq_cmp_si(mpq_srcptr, long, unsigned long);
int  __gmpq_cmp_ui(mpq_srcptr, unsigned long, unsigned long);
void __gmpq_swap(mpq_ptr, mpq_ptr);

// --- MPFR functions ---
const char* mpfr_get_version(void);
void mpfr_init2(mpfr_ptr, mpfr_prec_t);
void mpfr_clear(mpfr_ptr);
void mpfr_set_prec(mpfr_ptr, mpfr_prec_t);
int  mpfr_set(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_set_d(mpfr_ptr, double, mpfr_rnd_t);
int  mpfr_set_si(mpfr_ptr, long, mpfr_rnd_t);
int  mpfr_set_ui(mpfr_ptr, unsigned long, mpfr_rnd_t);
int  mpfr_set_z(mpfr_ptr, mpz_srcptr, mpfr_rnd_t);
int  mpfr_set_q(mpfr_ptr, mpq_srcptr, mpfr_rnd_t);
int  mpfr_set_str(mpfr_ptr, const char *, int, mpfr_rnd_t);
int  mpfr_get_z(mpz_ptr, mpfr_srcptr, mpfr_rnd_t);
double mpfr_get_d(mpfr_srcptr, mpfr_rnd_t);
void mpfr_swap(mpfr_ptr, mpfr_ptr);
int  mpfr_neg(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_abs(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_add(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_add_si(mpfr_ptr, mpfr_srcptr, long, mpfr_rnd_t);
int  mpfr_add_ui(mpfr_ptr, mpfr_srcptr, unsigned long, mpfr_rnd_t);
int  mpfr_sub(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_sub_si(mpfr_ptr, mpfr_srcptr, long, mpfr_rnd_t);
int  mpfr_mul(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_mul_si(mpfr_ptr, mpfr_srcptr, long, mpfr_rnd_t);
int  mpfr_mul_ui(mpfr_ptr, mpfr_srcptr, unsigned long, mpfr_rnd_t);
int  mpfr_mul_2si(mpfr_ptr, mpfr_srcptr, long, mpfr_rnd_t);
int  mpfr_div(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_div_ui(mpfr_ptr, mpfr_srcptr, unsigned long, mpfr_rnd_t);
int  mpfr_ui_div(mpfr_ptr, unsigned long, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_fma(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_fms(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_sqr(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_sqrt(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_rec_sqrt(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_rootn_ui(mpfr_ptr, mpfr_srcptr, unsigned long, mpfr_rnd_t);
int  mpfr_pow_ui(mpfr_ptr, mpfr_srcptr, unsigned long, mpfr_rnd_t);
int  mpfr_exp(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_log(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_log10(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_atan2(mpfr_ptr, mpfr_srcptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_sin_cos(mpfr_ptr, mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_sinh_cosh(mpfr_ptr, mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_tanh(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_cosh(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_const_pi(mpfr_ptr, mpfr_rnd_t);
int  mpfr_rint(mpfr_ptr, mpfr_srcptr, mpfr_rnd_t);
int  mpfr_cmp(mpfr_srcptr, mpfr_srcptr);
int  mpfr_cmp_d(mpfr_srcptr, double);
int  mpfr_cmp_ui(mpfr_srcptr, unsigned long);
int  mpfr_cmpabs(mpfr_srcptr, mpfr_srcptr);
int  mpfr_zero_p(mpfr_srcptr);
int  mpfr_snprintf(char *, size_t, const char *, ...);
int  mpfr_asprintf(char **, const char *, ...);
void mpfr_free_str(char *);

// --- MPC functions ---
const char* mpc_get_version(void);
void mpc_init2(mpc_ptr, mpfr_prec_t);
void mpc_clear(mpc_ptr);
int  mpc_set(mpc_ptr, mpc_srcptr, mpc_rnd_t);
int  mpc_set_d_d(mpc_ptr, double, double, mpc_rnd_t);
int  mpc_set_si(mpc_ptr, long, mpc_rnd_t);
int  mpc_set_fr_fr(mpc_ptr, mpfr_srcptr, mpfr_srcptr, mpc_rnd_t);
int  mpc_conj(mpc_ptr, mpc_srcptr, mpc_rnd_t);
int  mpc_neg(mpc_ptr, mpc_srcptr, mpc_rnd_t);
int  mpc_add(mpc_ptr, mpc_srcptr, mpc_srcptr, mpc_rnd_t);
int  mpc_add_si(mpc_ptr, mpc_srcptr, long, mpc_rnd_t);
int  mpc_sub(mpc_ptr, mpc_srcptr, mpc_srcptr, mpc_rnd_t);
int  mpc_mul(mpc_ptr, mpc_srcptr, mpc_srcptr, mpc_rnd_t);
int  mpc_mul_fr(mpc_ptr, mpc_srcptr, mpfr_srcptr, mpc_rnd_t);
int  mpc_mul_i(mpc_ptr, mpc_srcptr, int, mpc_rnd_t);
int  mpc_sqr(mpc_ptr, mpc_srcptr, mpc_rnd_t);
int  mpc_div(mpc_ptr, mpc_srcptr, mpc_srcptr, mpc_rnd_t);
int  mpc_ui_div(mpc_ptr, unsigned long, mpc_srcptr, mpc_rnd_t);
int  mpc_sqrt(mpc_ptr, mpc_srcptr, mpc_rnd_t);
int  mpc_log(mpc_ptr, mpc_srcptr, mpc_rnd_t);
int  mpc_abs(mpfr_ptr, mpc_srcptr, mpfr_rnd_t);
int  mpc_norm(mpfr_ptr, mpc_srcptr, mpfr_rnd_t);
int  mpc_arg(mpfr_ptr, mpc_srcptr, mpfr_rnd_t);
}
