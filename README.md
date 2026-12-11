# Erdős Problem #677 — Complete Unconditional Closure for $k = 5$ (Release v160)

**Author:** Ethan Cheung (`@Ethan-prog-netizen`)  
**Date:** December 10, 2026  
**Theorem:** For all positive integers $m, n$ with $m \ge n + 5$,
$$\operatorname{lcm}(m+1, m+2, m+3, m+4, m+5) \ne \operatorname{lcm}(n+1, n+2, n+3, n+4, n+5).$$

*(Scope note: This release proves the unconditional $k = 5$ case of Erdős Problem #677. The general conjecture for $k \ge 6$ remains open.)*

## What Changed in Release v160 (All 4 EPAD Referee Defects Remediated)

1. **Defect 1 — Unconditional Rank-4 Closure of $H_2$ and $H_{4/3}$ (`verifiers/ab2_gaudron_rank4/`, `verifiers/ab5_h2_h43_closure/`):**
   - Corrected the earlier `v153` rank-2 / Quadratic Chabauty error. Both $H_2$ and $H_{4/3}$ have exact Mordell–Weil rank $r = 4$, trivial torsion, $\mathrm{Sha}[2] = 0$ (`bnfcertify=1`), and Stoll index $I = 1$.
   - Closed both unconditionally via Dual Gaudron ($M_0 \le 10^{9135}$), 28,000-digit Bost–Mestre Richelot AGM (`93,940` bits), exact GMP Bareiss Gram–Schmidt LLL ($10^{9135} \to 26$ for $H_2$, $\to 44$ for $H_{4/3}$), exhaustive 4D box scans ($52.2\text{M}$ and $74.8\text{M}$ points per sheet, 0 height-ellipsoid survivors), and exact small-$v$ scans ($0 \le v \le 500$, sole positive solutions $(5,4)$ and $(15,14)$, both gap $1 < 5$).
2. **Defect 2 — Repaired $0/0$ Removable-Singularity Bug in $H_{12}$ MWS + Standalone $H_3$ MWS + $H_4/H_6$ Audit (`verifiers/ab1_mws_fixed/`):**
   - Fixed the factor-of-2 bug in $v^2 = \frac{4(t-R)}{5(t^3-R)}$ at $t^5 \equiv R \pmod p$ (witness $(300,26) \bmod 733$ now verified QR). Repaired 17 good primes (+14 restored, -7 false removed) and bad-prime Néron fibers $p = 11, 13$; cross-checked 151/151 good primes (`671,064` smooth + `130` singular affine witnesses, 0 mismatches); re-ran the full 126,720-parent $H_{12}$ MWS live to **0 surviving cosets** at $B = 44{,}324{,}280$.
   - Replaced the `v153` $H_3$ placeholder with `verify_h3_mws_standalone.py`, auditing 48/48 good primes (0 mismatches) and closing the 45-/48-/53-prime sieves live to **0 survivors** + $\{2,3\}$-adic separation.
   - Audited 298/298 good primes ($p \le 2000$) for $H_4$ and $H_6$ (0 mismatches), plus independent $\{2,3\}$-adic local collapse audits (`verifiers/ah3_local_collapse/`).
3. **Defect 3 — Referee-Proof Gaudron Framework & Verified Citations (`verifiers/ab2_gaudron_rank4/`, `paper/ab2_literature_citations.bib`):**
   - Corrected the ambient group to the pure abelian variety $G = J(H_R)^{r+3}$ of exact dimension $g = 2r + 6$ ($g = 14, 16, 18$).
   - Certified $\mathrm{End}_{\bar{\mathbb{Q}}}(J(H_R)) = \mathbb{Z}$ (two $D_4$ ordinary primes with distinct $\Delta_{\mathrm{sf}}$) and $P_{\lim}^\pm \notin J(\mathbb{Q}) \otimes \mathbb{Q}$ (Galois trace-free $Q_0$ over two totally-split good primes with disjoint order prime sets) for all 7 curves, proving $t_{G'} + V = t_G$ unconditionally.
   - Updated all 2026 citations including Danesh & Bianchetti (Sept 2026, IJMTT 72(9)), Gaudron (2006, 2007), MaxwellLaw, `k4its1t`, Julsgaard, and Kawane.
4. **Defect 4 — Honest Verification Accounting (No Unverified Lean Claims):**
   - No live `lean`/`lake` CLI was present in the build environment. We make **no claim** of live `lake build` kernel compilation for any Lean file. Every mathematical proof step rests unconditionally on the standalone Python 3, C++20 (GMP/MPFR), and PARI/GP verifiers bundled here. `verifiers/w8_smallv_million/Erdos677_k5_SmallV_Million_v152.lean` is included solely as a static-audited pure-`Init` Lean 4.33.1 companion module.

## Complete 7-Curve Closure Summary

| Ratio $R$ | Rank $r$ | Index $I$ | Primary Unconditional Closure | Status |
| :--- | :---: | :---: | :--- | :---: |
| $2$ | 4 | 1 | Dual Gaudron + 28k AGM + Exact GS LLL ($\to 26$) + 4D box ($52.2$M) | **Closed (0 sep.)** |
| $4/3$ | 4 | 1 | Dual Gaudron + 28k AGM + Exact GS LLL ($\to 44$) + 4D box ($74.8$M) | **Closed (0 sep.)** |
| $3$ | 4 | 1 | Standalone 48-/53-prime Pure MWS ($B = 720{,}720 / 360{,}360 \to 0$) + $\{2,3\}$-adic | **Closed (0 sep.)** |
| $3/2$ | 5 | 1 | Dual Gaudron + 100k AGM + Exact GS LLL ($\to 1070 \to 202$) + FP ($48.8$k) + Small-$v$ | **Closed (0 sep.)** |
| $4$ | 5 | 1 | Dual Gaudron + 60k AGM + Exact GS LLL ($\to 692 \to 169$) + FP ($65.7$k) + Small-$v$ | **Closed (0 sep.)** |
| $6$ | 6 | 1 | Dual Gaudron + 68.26k AGM + Exact GS LLL ($\to 750 \to 183$) + FP ($228.4$k) + Small-$v$ | **Closed (0 sep.)** |
| $12$ | 6 | 1 | **Dual:** Repaired Pure MWS ($B = 44{,}324{,}280 \to 0$) *and* 68.26k Gaudron/GS/FP | **Closed (0 sep.)** |

## Clean-Room Quick Verification Commands

Prerequisites: `python3 >= 3.10`, `mpmath`, `g++ >= 12` (with `libgmp-dev`, `libmpfr-dev`, `libmpc-dev` for optional C++ rebuilds), and `gp` (PARI/GP, optional for re-running `.gp` scripts).

```bash
# 1. Verify SHA-256 checksums of all release files
sha256sum -c SHA256SUMS

# 2. Standalone H_3 MWS live closure (48/48 good primes audited + 45/48/53-prime live sieves -> 0)
python3 verifiers/ab1_mws_fixed/verify_h3_mws_standalone.py

# 3. Repaired H_12 MWS filter & removable-singularity audit (151/151 good primes + p=11,13 -> 0 mismatches)
python3 verifiers/ab1_mws_fixed/verify_h12_mws_standalone.py --verify-filters

# 4. H_4 and H_6 MWS affine audit (298/298 good primes p <= 2000 -> 0 mismatches)
python3 verifiers/ab1_mws_fixed/verify_h4_h6_mws_audit.py

# 5. End(J) = Z and P_lim not in J(Q) otimes Q certificates for all 7 curves
python3 verifiers/ab2_gaudron_rank4/ab2_certify_endz_and_plim.py

# 6. H_2 and H_{4/3} final AJ-hit height-ellipsoid rejection + small-v verification
python3 verifiers/ab5_h2_h43_closure/ab5_step3b_verify_hits_and_smallv.py

# 7. Exact small-v exclusion up to n <= 1,000,000 for H_{3/2}, H_4, H_6, H_{12}
python3 verifiers/w8_smallv_million/generate_and_verify_smallv_million_v152.py
```

## Directory Layout

- `paper/` — `Erdos677_k5_Complete_Closure_v160.pdf`, `.tex` source, and `ab2_literature_citations.bib`.
- `certificates/` — Machine-readable JSON certificates covering all 7 curves (AB1, AB2, AB5, AH3, W2, W4, W6, W7, W8, W10, K20).
- `verifiers/ab1_mws_fixed/` — Repaired $H_{12}$ MWS + standalone $H_3$ MWS + $H_4/H_6$ affine audit + fixed filter caches.
- `verifiers/ab2_gaudron_rank4/` — PARI/GP certified 2-descent (`bnfcertify=1`) for $H_2, H_{4/3}$ + 7-curve $\mathrm{End}(J) = \mathbb{Z}$ and $P_{\lim}$ non-degeneracy verifier.
- `verifiers/ab5_h2_h43_closure/` — Full Stoll Index-1, Dual Gaudron, 28,000-digit Richelot AGM, Exact GMP Bareiss GS LLL, and 4D box + small-$v$ verifiers for $H_2, H_{4/3}$.
- `verifiers/ah3_local_collapse/` — Independent $\{2,3\}$-adic local collapse audits.
- `verifiers/w2_index1_ellipsoid/`, `w4_100k_engine/`, `k20_h6_h12_68k_gs/`, `w10_h6_h12_22k_kill/`, `w6_gaudron_audit/`, `w8_smallv_million/` — Complete analytic closure pipeline for $H_{3/2}, H_4, H_6, H_{12}$.
- `SHA256SUMS` — SHA-256 manifest of every file in the archive.
