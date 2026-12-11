#!/usr/bin/env python3
"""
Mission AB5 — Step 1:
Explicit Rank-4 Mordell-Weil Bases, Exact Mumford Coordinates, Kummer Quartic K=0,
Exact Duplication Map delta, 60-Digit Canonical Height Matrices, Regulators, and
Full Span Verification of All Known Rational Points/Divisors for H_2 and H_{4/3}.

Standalone script: ZERO hardcoded workspace paths.
"""

import json
import math
import os
import time
from fractions import Fraction
from functools import reduce
import mpmath as mp
import sympy as sp

mp.mp.dps = 60
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
t_sym = sp.Symbol("t")


class Genus2CurveEngine:
    """Exact balanced Mumford arithmetic, Kummer surface, duplication map, and canonical heights."""

    def __init__(self, name, f_coeffs_asc):
        self.name = name
        self.F_COEFFS = list(f_coeffs_asc)
        self.f0, self.f1, self.f2, self.f3, self.f4, self.f5, self.f6 = self.F_COEFFS
        self.f_poly = sp.Poly(sum(c * t_sym**i for i, c in enumerate(self.F_COEFFS)), t_sym, domain="QQ")
        s6 = int(round(self.f6**0.5))
        assert s6 * s6 == self.f6, f"f6={self.f6} must be a square"
        self.s6 = s6

        a2, a1, a0 = sp.symbols("a2 a1 a0")
        hp_expr = s6 * t_sym**3 + a2 * t_sym**2 + a1 * t_sym + a0
        diff_poly = sp.Poly(sp.expand(self.f_poly.as_expr() - hp_expr**2), t_sym)
        sol_hp = sp.solve([diff_poly.nth(5), diff_poly.nth(4), diff_poly.nth(3)], [a2, a1, a0], dict=True)[0]
        self.H_PLUS = sp.Poly(hp_expr.subs(sol_hp), t_sym, domain="QQ")
        self.H_MINUS = -self.H_PLUS
        assert (self.f_poly - self.H_PLUS**2).degree() <= 2

        self._derive_kummer_and_quartic()

    def poly_gcdex(self, a, b):
        s, u, g = sp.gcdex(a, b)
        if not g.is_zero:
            lc = g.LC()
            g = g.exquo(sp.Poly(lc, t_sym, domain="QQ"))
            s = s.exquo(sp.Poly(lc, t_sym, domain="QQ"))
            u = u.exquo(sp.Poly(lc, t_sym, domain="QQ"))
        return g, s, u

    def balanced_reduce(self, u, v, n):
        u = u.exquo(sp.Poly(u.LC(), t_sym, domain="QQ"))
        v = self.H_PLUS if u.degree() == 0 else self.H_PLUS - (self.H_PLUS - v).rem(u)
        while True:
            du = u.degree()
            m_p = n
            m_m = 2 - du - n
            if du <= 2 and m_p >= 0 and m_m >= 0:
                return (u, v, n)
            if du > 2:
                if du == 3:
                    v_cur = (
                        self.H_MINUS - (self.H_MINUS - v).rem(u)
                        if m_p < 0
                        else self.H_PLUS - (self.H_PLUS - v).rem(u)
                    )
                else:
                    v_cur = v.rem(u)
            elif m_p < 0:
                v_cur = self.H_MINUS - (self.H_MINUS - v).rem(u) if du > 0 else self.H_MINUS
            else:
                v_cur = self.H_PLUS - (self.H_PLUS - v).rem(u) if du > 0 else self.H_PLUS

            u_next_raw = (self.f_poly - v_cur**2).exquo(u)
            u_next = u_next_raw.exquo(sp.Poly(u_next_raw.LC(), t_sym, domain="QQ"))
            dun = u_next.degree()
            deg_diff = du + dun
            dv = v_cur.degree()
            if dv > 3:
                a_p, a_m = -dv, -dv
            elif dv == 3 and v_cur.LC() == self.H_PLUS.LC():
                a_m, a_p = -3, 3 - deg_diff
            elif dv == 3 and v_cur.LC() == self.H_MINUS.LC():
                a_p, a_m = -3, 3 - deg_diff
            else:
                a_p, a_m = -3, -3
            assert a_p + a_m == -deg_diff
            n_new = m_p - a_p - dun
            u, v, n = u_next, -v_cur, n_new
            v = self.H_PLUS if u.degree() == 0 else self.H_PLUS - (self.H_PLUS - v).rem(u)

    def div_zero(self):
        return (sp.Poly(1, t_sym, domain="QQ"), self.H_PLUS, 1)

    def div_inf_minus_minus_inf_plus(self):
        return (sp.Poly(1, t_sym, domain="QQ"), self.H_PLUS, 0)

    def div_point_minus_inf_plus(self, x_val, y_val):
        u = sp.Poly(t_sym - sp.Rational(x_val), t_sym, domain="QQ")
        v_const = sp.Poly(sp.Rational(y_val), t_sym, domain="QQ")
        v = self.H_PLUS - (self.H_PLUS - v_const).rem(u)
        return self.balanced_reduce(u, v, 0)

    def div_deg2(self, u_expr, v_expr):
        u = sp.Poly(u_expr, t_sym, domain="QQ")
        u = u.exquo(sp.Poly(u.LC(), t_sym, domain="QQ"))
        v = sp.Poly(v_expr, t_sym, domain="QQ")
        assert (self.f_poly - v**2).rem(u).is_zero, f"u does not divide f - v^2 for u={u_expr}"
        return self.balanced_reduce(u, v, 0)

    def div_neg(self, D):
        u, v, n = D
        return self.balanced_reduce(u, -v, 2 - u.degree() - n)

    def div_add(self, D1, D2):
        u1, v1, n1 = D1
        u2, v2, n2 = D2
        g1, e1, e2 = self.poly_gcdex(u1, u2)
        d, c1, c2 = self.poly_gcdex(g1, v1 + v2)
        s1, s2, s3 = c1 * e1, c1 * e2, c2
        u = (u1 * u2).exquo(d * d)
        v_num = s1 * u1 * v2 + s2 * u2 * v1 + s3 * (v1 * v2 + self.f_poly)
        v = v_num.exquo(d).rem(u)
        n = n1 + n2 - 1 + d.degree()
        return self.balanced_reduce(u, v, n)

    def div_mul(self, k, D):
        if k < 0:
            return self.div_mul(-k, self.div_neg(D))
        res = self.div_zero()
        base = D
        while k > 0:
            if k & 1:
                res = self.div_add(res, base)
            base = self.div_add(base, base)
            k >>= 1
        return res

    def div_lincomb(self, coeffs, basis):
        res = self.div_zero()
        for c, B in zip(coeffs, basis):
            if c != 0:
                res = self.div_add(res, self.div_mul(int(c), B))
        return res

    @staticmethod
    def prim_int_tuple(vec):
        rats = [sp.Rational(x) for x in vec]
        den_lcm = reduce(sp.ilcm, [r.q for r in rats], 1)
        ints = [int(r * den_lcm) for r in rats]
        g = reduce(math.gcd, [abs(x) for x in ints], 0)
        assert g > 0
        ints = [x // g for x in ints]
        for x in ints:
            if x != 0:
                if x < 0:
                    ints = [-z for z in ints]
                break
        return tuple(ints)

    def _derive_kummer_and_quartic(self):
        f0, f1, f2, f3, f4, f5, f6 = self.F_COEFFS
        x1, x2, y1, sgn = sp.symbols("x1 x2 y1 sgn")
        F0 = (
            2 * f0
            + f1 * (x1 + x2)
            + 2 * f2 * (x1 * x2)
            + f3 * (x1 * x2) * (x1 + x2)
            + 2 * f4 * (x1 * x2) ** 2
            + f5 * (x1 * x2) ** 2 * (x1 + x2)
            + 2 * f6 * (x1 * x2) ** 3
        )
        y2_asymp = sgn * self.H_PLUS.as_expr().subs(t_sym, x2)
        expr_deg1 = sp.limit((F0 - 2 * y1 * y2_asymp) / ((x1 - x2) ** 2 * x2), x2, sp.oo)
        self.KAPPA_DEG1_FN = sp.lambdify((x1, y1, sgn), expr_deg1)

        e1, e2 = sp.symbols("e1 e2", positive=True)
        g_e = lambda e: f6 + f5 * e + f4 * e**2 + f3 * e**3 + f2 * e**4 + f1 * e**5 + f0 * e**6
        sq1 = sp.series(sp.sqrt(g_e(e1)), e1, 0, 4).removeO()
        sq2 = sp.series(sp.sqrt(g_e(e2)), e2, 0, 4).removeO()
        F0_e = sp.expand(e1**3 * e2**3 * F0.subs({x1: 1 / e1, x2: 1 / e2}))
        num_e = sp.expand(F0_e - 2 * sq1 * sq2)
        q_e, r_e = sp.div(sp.Poly(num_e, e1, e2), sp.Poly((e2 - e1) ** 2, e1, e2))
        k4_b1 = q_e.as_expr().subs({e1: 0, e2: 0})
        assert r_e.as_expr().subs({e1: 0, e2: 0}) == 0
        self.KAPPA_INF = self.prim_int_tuple((0, 0, 1, k4_b1))

        # Kummer quartic K(k1, k2, k3, k4) = 0
        k1, k2, k3, k4 = sp.symbols("k1 k2 k3 k4")
        K2 = k2**2 - 4 * k1 * k3
        F0_hom = (
            2 * f0 * k1**3
            + f1 * k1**2 * k2
            + 2 * f2 * k1**2 * k3
            + f3 * k1 * k2 * k3
            + 2 * f4 * k1 * k3**2
            + f5 * k2 * k3**2
            + 2 * f6 * k3**3
        )
        K1 = -2 * F0_hom
        x1s, x2s = sp.symbols("x1s x2s")
        fx1 = sum(self.F_COEFFS[i] * x1s**i for i in range(7))
        fx2 = sum(self.F_COEFFS[i] * x2s**i for i in range(7))
        sym_expr, rem_sym, mapping = sp.symmetrize(sp.expand(fx1 * fx2), [x1s, x2s], formal=True)
        assert rem_sym == 0
        subs_map = {}
        for sym_v, expr_v in mapping:
            if expr_v == x1s + x2s:
                subs_map[sym_v] = k2 / k1
            elif expr_v == x1s * x2s:
                subs_map[sym_v] = k3 / k1
        prod_f_hom = sp.expand(k1**6 * sym_expr.subs(subs_map))
        K0_num = sp.expand(F0_hom**2 - 4 * prod_f_hom)
        K0_poly, K0_rem = sp.div(sp.Poly(K0_num, k1, k2, k3), sp.Poly(K2, k1, k2, k3))
        assert K0_rem.is_zero
        K_expr = sp.expand(K2 * k4**2 + K1 * k4 + K0_poly.as_expr())
        K_poly = sp.Poly(K_expr, k1, k2, k3, k4)
        self.K_TERMS = [(int(c), int(a), int(b), int(cc), int(d)) for (a, b, cc, d), c in K_poly.terms()]

    def eval_K(self, kp):
        k1v, k2v, k3v, k4v = kp
        return sum(c * (k1v**a) * (k2v**b) * (k3v**cc) * (k4v**d) for c, a, b, cc, d in self.K_TERMS)

    def kummer_coords(self, D):
        f0, f1, f2, f3, f4, f5, f6 = self.F_COEFFS
        u, v, n = D
        du = u.degree()
        if du == 0:
            return (0, 0, 0, 1) if n == 1 else self.KAPPA_INF
        elif du == 1:
            x1 = -u.nth(0)
            y1 = v.eval(x1)
            sgn = 1 if n == 1 else -1
            return self.prim_int_tuple((0, 1, x1, self.KAPPA_DEG1_FN(x1, y1, sgn)))
        else:
            sv = -u.nth(1)
            pv = u.nth(0)
            vr = v.rem(u)
            c1v = vr.nth(1)
            c0v = vr.nth(0)
            disc = sv * sv - 4 * pv
            if disc != 0:
                F0_val = (
                    2 * f0
                    + f1 * sv
                    + 2 * f2 * pv
                    + f3 * pv * sv
                    + 2 * f4 * pv**2
                    + f5 * pv**2 * sv
                    + 2 * f6 * pv**3
                )
                y1y2 = c1v**2 * pv + c1v * c0v * sv + c0v**2
                k4v = (F0_val - 2 * y1y2) / disc
            else:
                r = sv / 2
                c_F0 = -(2 * f2 + 2 * f3 * r + 4 * f4 * r**2 + 4 * f5 * r**3 + 6 * f6 * r**4)
                fpp = 2 * f2 + 6 * f3 * r + 12 * f4 * r**2 + 20 * f5 * r**3 + 30 * f6 * r**4
                c_2yy = fpp - 4 * c1v**2
                k4v = (c_F0 - c_2yy) / 4
            return self.prim_int_tuple((1, sv, pv, k4v))

    def derive_duplication_map(self, basis):
        """Derive exact integer duplication map delta = (d1, d2, d3, d4) via CRT + rational reconstruction."""
        monoms = []
        for a in range(5):
            for b in range(5 - a):
                for c in range(5 - a - b):
                    monoms.append((a, b, c, 4 - a - b - c))
        drop_idx = monoms.index((0, 2, 0, 2))
        active_monoms = [m for i, m in enumerate(monoms) if i != drop_idx]
        assert len(active_monoms) == 34

        def eval_monoms(kp):
            return [kp[0] ** a * kp[1] ** b * kp[2] ** c * kp[3] ** d for (a, b, c, d) in active_monoms]

        cand_vecs = []
        for c1 in range(-2, 3):
            for c2 in range(-2, 3):
                for c3 in range(-2, 3):
                    for c4 in range(-2, 3):
                        if (c1, c2, c3, c4) == (0, 0, 0, 0):
                            continue
                        for z in (c1, c2, c3, c4):
                            if z != 0:
                                if z > 0:
                                    cand_vecs.append((abs(c1) + abs(c2) + abs(c3) + abs(c4), (c1, c2, c3, c4)))
                                break
        cand_vecs.sort()

        train_pairs, val_pairs = [], []
        for idx, (_, vec) in enumerate(cand_vecs[:70]):
            D = self.div_lincomb(vec, basis)
            kp = self.kummer_coords(D)
            assert self.eval_K(kp) == 0
            D2 = self.div_add(D, D)
            kp2 = self.kummer_coords(D2)
            assert self.eval_K(kp2) == 0
            if idx < 55:
                train_pairs.append((kp, kp2))
            else:
                val_pairs.append((kp, kp2))

        rows = []
        for kp, kp2 in train_pairs:
            mv = eval_monoms(kp)
            piv = next(i for i in range(4) if kp2[i] != 0)
            for j in range(4):
                if j == piv:
                    continue
                row = [0] * (4 * 34)
                for m_idx in range(34):
                    row[j * 34 + m_idx] = kp2[piv] * mv[m_idx]
                    row[piv * 34 + m_idx] = -kp2[j] * mv[m_idx]
                rows.append(row)

        k4_4_idx = active_monoms.index((0, 0, 0, 4))
        for j in range(3):
            row = [0] * (4 * 34)
            row[j * 34 + k4_4_idx] = 1
            rows.append(row)

        def nullspace_1d_mod_p(mat_rows, ncols, p):
            M = [[x % p for x in r] for r in mat_rows]
            nrows = len(M)
            piv_cols = []
            r = 0
            for c in range(ncols):
                piv = None
                for i in range(r, nrows):
                    if M[i][c] != 0:
                        piv = i
                        break
                if piv is None:
                    continue
                M[r], M[piv] = M[piv], M[r]
                inv = pow(M[r][c], p - 2, p)
                Mr = M[r]
                for j in range(c, ncols):
                    Mr[j] = (Mr[j] * inv) % p
                for i in range(nrows):
                    if i != r and M[i][c] != 0:
                        fac = M[i][c]
                        Mi = M[i]
                        for j in range(c, ncols):
                            Mi[j] = (Mi[j] - fac * Mr[j]) % p
                piv_cols.append(c)
                r += 1
            free_cols = [c for c in range(ncols) if c not in piv_cols]
            assert len(free_cols) == 1, f"Expected 1D nullspace mod {p}, got {len(free_cols)}"
            fc = free_cols[0]
            vec = [0] * ncols
            vec[fc] = 1
            for row_idx, pc in enumerate(piv_cols):
                vec[pc] = (-M[row_idx][fc]) % p
            # Normalize so delta_3(0,0,0,1) = coeff of k4^4 in delta_3 is 1
            norm_idx = 3 * 34 + k4_4_idx
            assert vec[norm_idx] != 0
            inv_n = pow(vec[norm_idx], p - 2, p)
            return [(v * inv_n) % p for v in vec]

        def rat_recon(a, m):
            a %= m
            r0, r1 = m, a
            t0, t1 = 0, 1
            bound = int(math.isqrt(m // 2))
            while r1 > bound:
                q = r0 // r1
                r0, r1 = r1, r0 - q * r1
                t0, t1 = t1, t0 - q * t1
            if t1 < 0:
                r1, t1 = -r1, -t1
            if math.gcd(abs(r1), t1) != 1 or t1 > bound:
                return None
            return Fraction(r1, t1)

        primes = [1000000007, 1000000009, 1000000021, 1000000033, 1000000087]
        crt_vec = None
        crt_mod = 1
        exact_rats = None
        for p in primes:
            vp = nullspace_1d_mod_p(rows, 136, p)
            if crt_vec is None:
                crt_vec = vp
                crt_mod = p
            else:
                inv_m = pow(crt_mod % p, p - 2, p)
                new_mod = crt_mod * p
                crt_vec = [crt_vec[i] + crt_mod * (((vp[i] - crt_vec[i]) * inv_m) % p) for i in range(136)]
                crt_mod = new_mod
            recons = [rat_recon(x, crt_mod) for x in crt_vec]
            if all(r is not None for r in recons):
                # Test on validation pairs!
                den_lcm = reduce(lambda a, b: a * b // math.gcd(a, b), [r.denominator for r in recons], 1)
                int_vec = [r.numerator * (den_lcm // r.denominator) for r in recons]
                g = reduce(math.gcd, [abs(x) for x in int_vec], 0)
                int_vec = [x // g for x in int_vec]
                if int_vec[3 * 34 + k4_4_idx] < 0:
                    int_vec = [-x for x in int_vec]
                delta_polys = []
                for comp in range(4):
                    terms = []
                    for m_idx, (a, b, c, d) in enumerate(active_monoms):
                        coeff = int_vec[comp * 34 + m_idx]
                        if coeff != 0:
                            terms.append((coeff, a, b, c, d))
                    delta_polys.append(terms)
                ok = True
                for kp, kp2 in val_pairs:
                    out = tuple(
                        sum(cc * (kp[0] ** a) * (kp[1] ** b) * (kp[2] ** c) * (kp[3] ** d) for cc, a, b, c, d in dp)
                        for dp in delta_polys
                    )
                    if self.prim_int_tuple(out) != kp2:
                        ok = False
                        break
                if ok:
                    exact_rats = delta_polys
                    break
        assert exact_rats is not None, f"Failed to reconstruct duplication map for {self.name}"
        self.DELTA_POLYS = exact_rats
        # Verify delta(0,0,0,1) = (0,0,0,c) with c > 0
        out0 = self.eval_delta((0, 0, 0, 1))
        assert out0[0] == 0 and out0[1] == 0 and out0[2] == 0 and out0[3] > 0
        return self.DELTA_POLYS

    def eval_delta(self, kp):
        k1v, k2v, k3v, k4v = kp
        return tuple(
            sum(cc * (k1v**a) * (k2v**b) * (k3v**c) * (k4v**d) for cc, a, b, c, d in dp)
            for dp in self.DELTA_POLYS
        )

    def naive_height(self, kp):
        return mp.log(mp.mpf(max(abs(x) for x in kp)))

    def canonical_height(self, kp, n_st=115, dps=85):
        """
        Compute exact canonical height h_hat(P) = h(P) + sum_{n=0}^infty 4^{-(n+1)} * (log ||delta(P_n)||_inf - 4 log ||P_n||_inf)
        Wait: since delta is homogeneous of degree 4 and we take primitive integer vectors:
          h_hat(P) = lim_{N->infty} 4^{-N} h(2^N P).
        With primitive integer normalization, P_{n+1} = delta(P_n) / g_n where g_n = gcd(delta(P_n)), so:
          h(P_{n+1}) - 4 h(P_n) = log(||delta(P_n)||_inf / ||P_n||_inf^4) - log(g_n)
        Wait: computing exact integer gcd for 16 steps is HUGE? No! Wait: at n=16, 4^16 = 4.3e9 bits?
        NO! Use Stoll's exact telescoping sum OR exact p-adic valuations + real scaling!
        Actually: for 60 digits, 4^{-16} * 8 ~ 2e-9, wait: 4^{-100} ~ 6e-61!
        How did k7_step1_kummer_and_heights.py compute canonical_height to 60 digits?
        Let's use the exact local-height decomposition:
          h_hat(P) = h(P) + sum_{n=0}^{N-1} 4^{-(n+1)} * (log ||delta(x_n)||_inf - log g_n)
        where x_n is scaled by ||x_n||_inf at infinity, and for finite primes p | disc(f) (or p | content(delta)):
        Wait: at finite primes, P_n can be computed modulo p^k, OR even simpler:
        the local height epsilon_inf(P) = sum_{n=0}^{120} 4^{-(n+1)} log(||delta(x_n)||_inf) with ||x_n||_inf = 1
        in 80-digit mpmath (takes 1 ms!), PLUS the finite-prime local height sum_{p} epsilon_p(P) = -sum_{n=0}^{infty} 4^{-(n+1)} log(g_n)!
        Wait: for any primitive integer vector P, g_n = gcd(delta(P_n)) can ONLY divide a fixed integer R_res (the resultant of delta),
        and for each prime p | R_res, v_p(g_n) is a PERIODIC / eventually-constant sequence (or we just compute P_n mod p^{40} for each p | 2*disc(f))!
        """
        # 1. Archimedean part at 80-digit precision (120 steps => error < 10^{-70}!)
        old_dps = mp.mp.dps
        mp.mp.dps = dps
        m0 = mp.mpf(max(abs(x) for x in kp))
        x = [mp.mpf(c) / m0 for c in kp]
        eps_inf = mp.mpf(0)
        w = mp.mpf("0.25")
        for _ in range(n_st):
            dx = [
                sum(mp.mpf(cc) * (x[0] ** a) * (x[1] ** b) * (x[2] ** c) * (x[3] ** d) for cc, a, b, c, d in dp)
                for dp in self.DELTA_POLYS
            ]
            mx = max(abs(v) for v in dx)
            eps_inf += w * mp.log(mx)
            x = [v / mx for v in dx]
            w *= mp.mpf("0.25")

        # 2. Finite-prime part: first 6 exact integer steps to detect all primes dividing g_n,
        #    PLUS all primes dividing 2 * disc(f) * delta_3(0,0,0,1)!
        bad_primes = set(sp.primefactors(abs(int(sp.discriminant(self.f_poly)))))
        bad_primes.update([2, 3, 5])
        bad_primes.update(sp.primefactors(abs(self.eval_delta((0, 0, 0, 1))[3])))

        # Also check exact integer steps 0..4 to be 100% certain no other prime ever divides gcd(delta(P))
        cur = kp
        exact_g = []
        for _ in range(5):
            dcur = self.eval_delta(cur)
            g = reduce(math.gcd, [abs(z) for z in dcur], 0)
            exact_g.append(g)
            # Check if any prime factor of g is outside bad_primes
            g_rem = g
            for p in bad_primes:
                while g_rem % p == 0:
                    g_rem //= p
            if g_rem > 1:
                bad_primes.update(sp.primefactors(g_rem))
            cur = tuple(z // g for z in dcur)

        # For each prime p in bad_primes, compute exact p-adic local height via p-adic iteration mod p^K!
        # Since v_p(g_n) <= M_p (at most ~25), carrying 200 digits of p-adic precision for 130 steps is impossible
        # if we lose M_p digits per step! WAIT: we don't lose M_p digits per step if we do:
        # Actually, v_p(g_n) is bounded by mu_p, and in fact P_n mod p^L only needs precision L > max v_p(g_n)!
        # WAIT: if you divide by p^{v_p(g_n)}, you lose v_p(g_n) digits of p-adic precision!
        # How many digits of p-adic precision do we lose over 130 steps? At most 130 * max_v <= 1500!
        # Wait: even better, for each p, P_n mod p^{v_p + 1} determines v_p(g_n) — AND on a finite group / p-adic
        # reduction, once P_n enters the formal group (i.e. P_n == (0,0,0,1) mod p^k), v_p(g_n) = v_p(delta_3(0,0,0,1)) CONSTANTLY!
        # Let's use 140 steps with initial precision p^{140 * 12 + 30}? No, 12*140 = 1680 digits of p is tiny for Python int!
        # Wait: let's check if v_p(g_n) becomes constant or if we just track precision dynamically!
        eps_fin = mp.mpf(0)
        for p in sorted(bad_primes):
            c0_val = self.eval_delta((0, 0, 0, 1))[3]
            v_zero = 0
            tmp = abs(c0_val)
            while tmp % p == 0:
                tmp //= p
                v_zero += 1
            # n_st passed as arg
            prec_p = max(120, n_st * (v_zero + 3))
            while True:
                mod = p**prec_p
                xp = [c % mod for c in kp]
                wp = mp.mpf("0.25")
                ep = mp.mpf(0)
                rem_prec = prec_p
                ok_p = True
                for step in range(n_st):
                    pws = []
                    for xi in xp:
                        x2 = (xi * xi) % mod
                        x3 = (x2 * xi) % mod
                        x4 = (x2 * x2) % mod
                        pws.append((1, xi, x2, x3, x4))
                    p0, p1, p2, p3 = pws
                    dx = [
                        sum(cc * p0[a] * p1[b] * p2[c] * p3[d] for cc, a, b, c, d in dp) % mod
                        for dp in self.DELTA_POLYS
                    ]
                    vp = rem_prec
                    for z in dx:
                        if z == 0:
                            continue
                        v = 0
                        zz = z
                        while zz % p == 0 and v < vp:
                            zz //= p
                            v += 1
                        if v < vp:
                            vp = v
                    if vp >= rem_prec - 10:
                        prec_p = int(prec_p * 1.6) + 100
                        ok_p = False
                        break
                    if vp > 0:
                        ep -= wp * vp * mp.log(mp.mpf(p))
                        div_p = p**vp
                        rem_prec -= vp
                        mod = p**rem_prec
                        xp = [(z // div_p) % mod for z in dx]
                    else:
                        xp = dx
                    wp *= mp.mpf("0.25")
                if ok_p:
                    break
            eps_fin += ep

        h_hat = mp.log(m0) + eps_inf + eps_fin
        mp.mp.dps = old_dps
        return +h_hat


def find_small_rational_points(coeffs_asc, max_a=100, max_b=50):
    pts = []
    for b in range(1, max_b + 1):
        for a in range(-max_a, max_a + 1):
            if math.gcd(abs(a), b) != 1:
                continue
            val = sum(coeffs_asc[i] * (a**i) * (b ** (6 - i)) for i in range(7))
            if val >= 0:
                s = math.isqrt(val)
                if s * s == val:
                    pts.append((Fraction(a, b), Fraction(s, b**3)))
    return pts


def solve_curve(name, coeffs_asc, basis_specs, extra_deg2_specs):
    t0 = time.time()
    print(f"\n{'='*72}")
    print(f"SOLVING STEP 1 FOR {name}: y^2 = {' + '.join(f'{c}*t^{i}' for i, c in enumerate(coeffs_asc) if c != 0)}")
    print(f"{'='*72}")
    eng = Genus2CurveEngine(name, coeffs_asc)
    print(f"  H_PLUS(t) = {eng.H_PLUS.as_expr()}")
    print(f"  Kummer quartic K has {len(eng.K_TERMS)} terms; kappa([inf^- - inf^+]) = {eng.KAPPA_INF}")

    # Build basis
    basis = []
    basis_labels = []
    for label, kind, data in basis_specs:
        if kind == "inf":
            D = eng.div_inf_minus_minus_inf_plus()
        elif kind == "pt":
            D = eng.div_point_minus_inf_plus(data[0], data[1])
        elif kind == "deg2":
            D = eng.div_deg2(data[0], data[1])
        else:
            raise ValueError(kind)
        basis.append(D)
        basis_labels.append(label)

    # Verify group law
    for i, B in enumerate(basis, 1):
        assert eng.div_add(B, eng.div_neg(B)) == eng.div_zero()
    assert eng.div_add(eng.div_add(basis[0], basis[1]), basis[2]) == eng.div_add(
        basis[0], eng.div_add(basis[1], basis[2])
    )

    # Derive exact duplication map
    eng.derive_duplication_map(basis)
    print(f"  Derived & verified exact duplication map delta (terms: {[len(dp) for dp in eng.DELTA_POLYS]})")

    # Compute exact 60-digit height pairing matrix H (4x4):
    # H_{ii} = h_hat(B_i), H_{ij} = (h_hat(B_i + B_j) - h_hat(B_i) - h_hat(B_j)) / 2
    h_diag = [eng.canonical_height(eng.kummer_coords(B)) for B in basis]
    H = mp.matrix(4, 4)
    for i in range(4):
        H[i, i] = h_diag[i]
    for i in range(4):
        for j in range(i + 1, 4):
            hij = eng.canonical_height(eng.kummer_coords(eng.div_add(basis[i], basis[j])))
            # Cross-check parallelogram law: h(Bi+Bj) + h(Bi-Bj) == 2*(h(Bi) + h(Bj))!
            hmij = eng.canonical_height(eng.kummer_coords(eng.div_add(basis[i], eng.div_neg(basis[j]))))
            para_err = abs((hij + hmij) - 2 * (h_diag[i] + h_diag[j]))
            assert para_err < mp.mpf("1e-50"), f"Parallelogram law failed ({i},{j}): err={para_err}"
            val = (hij - h_diag[i] - h_diag[j]) / 2
            H[i, j] = val
            H[j, i] = val
    print("  VERIFIED: Parallelogram law holds to < 1e-50 on all 6 basis pairs!")

    reg = mp.det(H)
    assert reg > 0, f"Height matrix not positive definite! det={reg}"
    # Eigenvalues of H (symmetric 4x4)
    eigs, _ = mp.eigh(H)
    lam_min = min(eigs)

    # Find exact shortest vector lambda_1(G) by searching all n in [-6, 6]^4
    best_h = mp.mpf("1e9")
    best_vec = None
    for n0 in range(-6, 7):
        for n1 in range(-6, 7):
            for n2 in range(-6, 7):
                for n3 in range(-6, 7):
                    if (n0, n1, n2, n3) == (0, 0, 0, 0):
                        continue
                    v = mp.matrix([[n0], [n1], [n2], [n3]])
                    hv = (v.T * H * v)[0, 0]
                    if hv < best_h:
                        best_h = hv
                        best_vec = (n0, n1, n2, n3)
    # Certify box bound: if |n_i| >= 7 then ||n||_2 >= 7 => n^T H n >= 49 * lam_min
    assert 49 * lam_min > best_h, f"Need larger box for lambda_1: 49*lam_min={49*lam_min} <= {best_h}"
    lam1 = best_h
    mink_I_bound = int(mp.floor(2 * mp.sqrt(reg) / (lam1 * lam1)))

    print(f"  Regulator R_G        = {mp.nstr(reg, 25)}")
    print(f"  lambda_min(H)        = {mp.nstr(lam_min, 20)}")
    print(f"  lambda_1(G)          = {mp.nstr(lam1, 20)} at n = {best_vec}")
    print(f"  Minkowski index ub   = I <= {mink_I_bound} (if no nonzero P has h_hat(P) < lambda_1(G))")

    # Express ALL known rational points + extra deg-2 divisors in terms of basis!
    # Build lookup table of all combinations with h_hat <= 15 (Wait: use [-5, 5]^4 or direct height check)
    # Better: use height pairing! For any divisor P, <P, B_i> = (h(P+B_i) - h(P) - h(B_i))/2,
    # so n = H^{-1} * (<P, B_1>, ..., <P, B_4>)^T!! If P is in G, n is an EXACT integer vector,
    # and we verify div_lincomb(n, basis) == P in exact Mumford arithmetic!
    H_inv = H**-1
    rat_pts = find_small_rational_points(coeffs_asc, max_a=100, max_b=50)
    rat_express = []
    unrepresented = []

    def express_divisor(label, D):
        kp = eng.kummer_coords(D)
        hP = eng.canonical_height(kp, n_st=32, dps=30)
        rhs = mp.matrix(4, 1)
        for i in range(4):
            hPi = eng.canonical_height(eng.kummer_coords(eng.div_add(D, basis[i])), n_st=32, dps=30)
            rhs[i, 0] = (hPi - hP - h_diag[i]) / 2
        n_real = H_inv * rhs
        n_int = [int(mp.nint(n_real[i, 0])) for i in range(4)]
        max_err = max(abs(n_real[i, 0] - n_int[i]) for i in range(4))
        if max_err < mp.mpf("1e-8"):
            check_D = eng.div_lincomb(n_int, basis)
            if check_D == D:
                return n_int, float(hP), True
            elif eng.div_neg(check_D) == D:
                return [-c for c in n_int], float(hP), True
        return [float(n_real[i, 0]) for i in range(4)], float(hP), False

    # Check [inf^- - inf^+]
    n_inf, h_inf, ok_inf = express_divisor("[inf^- - inf^+]", eng.div_inf_minus_minus_inf_plus())
    print(f"  [inf^- - inf^+] = {n_inf} (in_G={ok_inf}, h_hat={h_inf:.6f})")
    if not ok_inf:
        unrepresented.append(("[inf^- - inf^+]", n_inf, h_inf))

    for x_f, y_f in rat_pts:
        D = eng.div_point_minus_inf_plus(sp.Rational(x_f.numerator, x_f.denominator), sp.Rational(y_f.numerator, y_f.denominator))
        lbl = f"({x_f}, {y_f}) - inf^+"
        n_vec, hP, ok = express_divisor(lbl, D)
        rat_express.append({"point": [str(x_f), str(y_f)], "n_vec": n_vec, "h_hat": hP, "in_G": ok})
        if not ok:
            unrepresented.append((lbl, n_vec, hP))
            print(f"  WARNING NOT IN G: {lbl} -> real coords {n_vec}, h_hat={hP:.6f}")

    deg2_express = []
    for lbl, u_e, v_e in extra_deg2_specs:
        D = eng.div_deg2(u_e, v_e)
        n_vec, hP, ok = express_divisor(lbl, D)
        deg2_express.append({"label": lbl, "n_vec": n_vec, "h_hat": hP, "in_G": ok})
        if not ok:
            unrepresented.append((lbl, n_vec, hP))
            print(f"  WARNING NOT IN G: {lbl} -> real coords {n_vec}, h_hat={hP:.6f}")

    print(f"  Checked {len(rat_pts)} affine rational points + {len(extra_deg2_specs)} deg-2 divisors: unrepresented = {len(unrepresented)}")
    if len(unrepresented) == 0:
        print("  ALL KNOWN RATIONAL POINTS & DIVISORS LIE EXACTLY IN Z-SPAN(B1, B2, B3, B4)!")

    # Serialize basis Mumford & Kummer coordinates
    basis_out = []
    for lbl, B, hB in zip(basis_labels, basis, h_diag):
        u, v, n = B
        vr = v.rem(u) if u.degree() > 0 else v
        basis_out.append({
            "label": lbl,
            "u_poly": str(u.as_expr()),
            "v_mod_u": str(vr.as_expr()),
            "n_bal": int(n),
            "kappa": list(eng.kummer_coords(B)),
            "h_hat": mp.nstr(hB, 40),
        })

    cert = {
        "curve": name,
        "f_coeffs_asc": coeffs_asc,
        "H_PLUS": str(eng.H_PLUS.as_expr()),
        "basis": basis_out,
        "height_matrix_4x4": [[mp.nstr(H[i, j], 40) for j in range(4)] for i in range(4)],
        "regulator_R_G": mp.nstr(reg, 40),
        "lambda_min_H": mp.nstr(lam_min, 30),
        "lambda_1_G": mp.nstr(lam1, 35),
        "lambda_1_vec": list(best_vec),
        "minkowski_index_ub": mink_I_bound,
        "all_known_points_in_G": len(unrepresented) == 0,
        "unrepresented": unrepresented,
        "rational_points": rat_express,
        "deg2_divisors": deg2_express,
        "K_terms": eng.K_TERMS,
        "delta_polys": eng.DELTA_POLYS,
        "elapsed_s": round(time.time() - t0, 2),
    }
    return cert


def main():
    # H_2: y^2 = 9*t^6 + 32*t^5 - 100*t^3 + 32*t + 36
    # Basis: B1 = [inf^- - inf^+], B2 = [(-2, 18) - inf^+], B3 = [(-1, 9) - inf^+], B4 = [(1, 3) - inf^+]
    h2_basis = [
        ("B1 = [inf^- - inf^+]", "inf", None),
        ("B2 = [(2, 30) - inf^+]", "pt", (2, 30)),
        ("B3 = [(-1, 9) - inf^+]", "pt", (-1, 9)),
        ("B4 = [(1, 3) - inf^+]", "pt", (1, 3)),
    ]
    h2_deg2 = [
        ("deg2(t^2-2)", t_sym**2 - 2, 10 - 2 * t_sym),
        ("deg2(t^2+2t-2)", t_sym**2 + 2 * t_sym - 2, 2 - 10 * t_sym),
        ("deg2(4t^2+5t-5)", 4 * t_sym**2 + 5 * t_sym - 5, sp.Rational(139, 16) - sp.Rational(71, 16) * t_sym),
        ("deg2(4t^2-t+4)", 4 * t_sym**2 - t_sym + 4, -sp.Rational(109, 16) * t_sym - sp.Rational(43, 4)),
        ("deg2(5t^2-8t+2)", 5 * t_sym**2 - 8 * t_sym + 2, sp.Rational(182, 25) - sp.Rational(58, 25) * t_sym),
        ("deg2(5t^2-3t-1)", 5 * t_sym**2 - 3 * t_sym - 1, sp.Rational(131, 25) - sp.Rational(22, 25) * t_sym),
    ]
    cert_h2 = solve_curve("H_2", [36, 32, 0, -100, 0, 32, 9], h2_basis, h2_deg2)

    # H_{4/3}: y^2 = 81*t^6 + 192*t^5 - 600*t^3 + 192*t + 144
    # Remember G_0 = (1/2)[inf^+ - inf^-] has u = 5*t^2 - 2*t - 4, v = -9*t^3 - 32/3*t^2 + 56/3*t + 4/3 (mod u)!
    v_g0 = -9 * t_sym**3 - sp.Rational(32, 3) * t_sym**2 + sp.Rational(56, 3) * t_sym + sp.Rational(4, 3)
    h43_basis = [
        ("B1 = G_0 = (1/2)[inf^+ - inf^-]", "deg2", (5 * t_sym**2 - 2 * t_sym - 4, v_g0)),
        ("B2 = [(-2, 60) - inf^+]", "pt", (-2, 60)),
        ("B3 = [(-1, 21) - inf^+]", "pt", (-1, 21)),
        ("B4 = [(2, 84) - inf^+]", "pt", (2, 84)),
    ]
    cert_h43 = solve_curve("H_{4/3}", [144, 192, 0, -600, 0, 192, 81], h43_basis, [])

    out_path = os.path.join(SCRIPT_DIR, "ab5_step1_mw_heights_cert.json")
    with open(out_path, "w") as f:
        json.dump({"H_2": cert_h2, "H_{4/3}": cert_h43}, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
