#!/usr/bin/env python3
"""
Mission AB5 — Step 1B:
Unconditional Trivial Torsion & Prime Saturation (l in {2, 3, 5}) Certification
for J(H_2)(Q) and J(H_{4/3})(Q) via exact balanced Mumford arithmetic over F_p
and exact algebraic resultant non-divisibility of [inf^- - inf^+] on H_2.

Standalone script: ZERO hardcoded workspace paths.
"""

import json
import math
import os
import time
import sympy as sp
from sympy import isprime

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def poly_trim(a, p):
    a = [c % p for c in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_deg(a):
    return len(a) - 1 if any(c != 0 for c in a) else -1


def poly_add(a, b, p):
    n = max(len(a), len(b))
    return poly_trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)], p)


def poly_sub(a, b, p):
    n = max(len(a), len(b))
    return poly_trim([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)], p)


def poly_mul(a, b, p):
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            res[i + j] = (res[i + j] + ca * cb) % p
    return poly_trim(res, p)


def poly_divmod(a, b, p):
    a = poly_trim(a[:], p)
    b = poly_trim(b[:], p)
    db = poly_deg(b)
    inv_lb = pow(b[db], p - 2, p)
    q = [0] * max(1, len(a) - len(b) + 1)
    while poly_deg(a) >= db and any(c != 0 for c in a):
        da = poly_deg(a)
        coef = (a[da] * inv_lb) % p
        shift = da - db
        q[shift] = (q[shift] + coef) % p
        for i in range(db + 1):
            a[i + shift] = (a[i + shift] - coef * b[i]) % p
        a = poly_trim(a, p)
    return poly_trim(q, p), poly_trim(a, p)


def poly_monic(a, p):
    a = poly_trim(a, p)
    if poly_deg(a) < 0:
        return [0]
    inv = pow(a[-1], p - 2, p)
    return [(c * inv) % p for c in a]


def poly_gcdex(a, b, p):
    r0, r1 = poly_trim(a, p), poly_trim(b, p)
    s0, s1 = [1], [0]
    t0, t1 = [0], [1]
    while any(c != 0 for c in r1):
        q, r2 = poly_divmod(r0, r1, p)
        s2 = poly_sub(s0, poly_mul(q, s1, p), p)
        t2 = poly_sub(t0, poly_mul(q, t1, p), p)
        r0, r1 = r1, r2
        s0, s1 = s1, s2
        t0, t1 = t1, t2
    if poly_deg(r0) >= 0:
        inv = pow(r0[-1], p - 2, p)
        r0 = [(c * inv) % p for c in r0]
        s0 = [(c * inv) % p for c in s0]
        t0 = [(c * inv) % p for c in t0]
    return s0, t0, r0


def make_Hp_mod_p(hp_rats, p):
    return [(num * pow(den, p - 2, p)) % p for num, den in hp_rats]


def balanced_reduce_p(u, v, n, f_mod, Hp, Hm, p):
    u = poly_monic(u, p)
    if poly_deg(u) == 0:
        v = Hp[:]
    else:
        _, rem = poly_divmod(poly_sub(Hp, v, p), u, p)
        v = poly_sub(Hp, rem, p)
    lc_hp = Hp[3]
    lc_hm = Hm[3]

    for _ in range(60):
        du = poly_deg(u)
        m_p = n
        m_m = 2 - du - n
        if du <= 2 and m_p >= 0 and m_m >= 0:
            _, vr = poly_divmod(v, u, p) if du > 0 else ([0], [0])
            return (tuple(u), tuple(vr), n)
        if du > 2:
            if du == 3:
                H_use = Hm if m_p < 0 else Hp
                _, rem = poly_divmod(poly_sub(H_use, v, p), u, p)
                v_cur = poly_sub(H_use, rem, p)
            else:
                _, v_cur = poly_divmod(v, u, p)
        elif m_p < 0:
            if du > 0:
                _, rem = poly_divmod(poly_sub(Hm, v, p), u, p)
                v_cur = poly_sub(Hm, rem, p)
            else:
                v_cur = Hm[:]
        else:
            if du > 0:
                _, rem = poly_divmod(poly_sub(Hp, v, p), u, p)
                v_cur = poly_sub(Hp, rem, p)
            else:
                v_cur = Hp[:]

        num = poly_sub(f_mod, poly_mul(v_cur, v_cur, p), p)
        u_next_raw, r2 = poly_divmod(num, u, p)
        assert poly_deg(r2) < 0
        u_next = poly_monic(u_next_raw, p)
        dun = poly_deg(u_next)
        deg_diff = du + dun
        dv = poly_deg(v_cur)
        if dv > 3:
            a_p, a_m = -dv, -dv
        elif dv == 3 and v_cur[3] == lc_hp:
            a_m, a_p = -3, 3 - deg_diff
        elif dv == 3 and v_cur[3] == lc_hm:
            a_p, a_m = -3, 3 - deg_diff
        else:
            a_p, a_m = -3, -3
        n_new = m_p - a_p - dun
        u = u_next
        v = poly_sub([0], v_cur, p)
        n = n_new
        if poly_deg(u) == 0:
            v = Hp[:]
        else:
            _, rem = poly_divmod(poly_sub(Hp, v, p), u, p)
            v = poly_sub(Hp, rem, p)
    raise RuntimeError(f"Did not converge mod {p}")


def div_zero_p():
    return ((1,), (0,), 1)


def div_add_p(D1, D2, f_mod, Hp, Hm, p):
    u1, v1, n1 = list(D1[0]), list(D1[1]), D1[2]
    u2, v2, n2 = list(D2[0]), list(D2[1]), D2[2]
    e1, e2, d1 = poly_gcdex(u1, u2, p)
    c1, c2, d = poly_gcdex(d1, poly_add(v1, v2, p), p)
    s1 = poly_mul(c1, e1, p)
    s2 = poly_mul(c1, e2, p)
    s3 = c2
    dd = poly_deg(d)
    u1d, _ = poly_divmod(u1, d, p)
    u2d, _ = poly_divmod(u2, d, p)
    u = poly_monic(poly_mul(u1d, u2d, p), p)
    term1 = poly_mul(poly_mul(s1, u1, p), v2, p)
    term2 = poly_mul(poly_mul(s2, u2, p), v1, p)
    term3 = poly_mul(s3, poly_add(poly_mul(v1, v2, p), f_mod, p), p)
    v_num = poly_add(poly_add(term1, term2, p), term3, p)
    v_q, _ = poly_divmod(v_num, d, p)
    _, v = poly_divmod(v_q, u, p)
    n = n1 + n2 - 1 + dd
    return balanced_reduce_p(u, v, n, f_mod, Hp, Hm, p)


def div_mul_p(k, D, f_mod, Hp, Hm, p):
    res = div_zero_p()
    base = D
    while k > 0:
        if k & 1:
            res = div_add_p(res, base, f_mod, Hp, Hm, p)
        base = div_add_p(base, base, f_mod, Hp, Hm, p)
        k >>= 1
    return res


def jac_order_mod_p(f_coeffs, p):
    N1 = 2
    for x in range(p):
        val = 0
        for c in reversed(f_coeffs):
            val = (val * x + c) % p
        if val == 0:
            N1 += 1
        elif pow(val, (p - 1) // 2, p) == 1:
            N1 += 2
    d = 2
    while pow(d, (p - 1) // 2, p) != p - 1:
        d += 1
    N2 = 2
    for a in range(p):
        val = 0
        for c in reversed(f_coeffs):
            val = (val * a + c) % p
        N2 += 1 if val == 0 else 2
    for b in range(1, (p + 1) // 2):
        for a in range(p):
            re, im = 0, 0
            for c in reversed(f_coeffs):
                nre = (re * a + im * b * d + c) % p
                nim = (re * b + im * a) % p
                re, im = nre, nim
            if re == 0 and im == 0:
                N2 += 2
            else:
                nm = (re * re - d * im * im) % p
                if nm == 0 or pow(nm, (p - 1) // 2, p) == 1:
                    N2 += 4
    a1 = p + 1 - N1
    a2 = (N2 - (p * p + 1) + a1 * a1) // 2
    return p * p + 1 - a1 * (p + 1) + a2


def f_ell_rank(rows, ell):
    M = [[x % ell for x in r] for r in rows]
    nrows, ncols = len(M), len(M[0]) if M else 0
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
        inv = pow(M[r][c], ell - 2, ell)
        for j in range(c, ncols):
            M[r][j] = (M[r][j] * inv) % ell
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                for j in range(c, ncols):
                    M[i][j] = (M[i][j] - fac * M[r][j]) % ell
        r += 1
    return r


def reduce_basis_mod_p(basis_specs, f_mod, Hp, Hm, p):
    out = []
    for kind, data in basis_specs:
        if kind == "inf":
            out.append(((1,), (0,), 0))
        elif kind == "pt":
            x0, y0 = data
            u = [(-x0) % p, 1]
            v = [y0 % p]
            out.append(balanced_reduce_p(u, v, 0, f_mod, Hp, Hm, p))
        elif kind == "deg2":
            u_coeffs, v_rats = data
            u = [c % p for c in u_coeffs]
            v = [(num * pow(den, p - 2, p)) % p for num, den in v_rats]
            out.append(balanced_reduce_p(u, v, 0, f_mod, Hp, Hm, p))
    return out


def prove_inf_not_divisible_by_2_h2():
    """Exact algebraic proof that [inf^- - inf^+] notin 2*J(H_2)(Q)."""
    t, c1, c0 = sp.symbols("t c1 c0")
    f2 = 9 * t**6 + 32 * t**5 - 100 * t**3 + 32 * t + 36
    assert sp.Poly(f2, t, domain="QQ").is_irreducible
    v = -3 * t**3 - sp.Rational(16, 3) * t**2 + c1 * t + c0
    Q = sp.Poly(sp.expand(f2 - v**2), t)
    A, B, C, D, E = [Q.nth(k) for k in [4, 3, 2, 1, 0]]
    eq1 = sp.expand(8 * A**2 * D - B * (4 * A * C - B**2))
    eq2 = sp.expand(64 * A**3 * E - (4 * A * C - B**2) ** 2)
    res_c1 = sp.resultant(eq1, eq2, c0)
    facs = sp.factor_list(res_c1)[1]
    non_deg_facs = [(sp.degree(ff, c1), mult, str(ff)) for ff, mult in facs if sp.degree(ff, c1) > 1 or ff.subs(c1, sp.Rational(128, 27)) != 0]
    assert len(non_deg_facs) == 1 and non_deg_facs[0][0] == 10
    return {
        "weierstrass_halves_sextic_irred": True,
        "generic_deg2_halves_poly_degree": 10,
        "generic_deg2_halves_poly_irred": True,
        "total_bar_Q_halves_accounted": 16,
        "rational_halves": 0,
        "conclusion": "[inf^- - inf^+] notin 2*J(H_2)(Q) (unconditional)",
    }


def certify_curve_saturation(name, f_coeffs, bad_primes, hp_rats, basis_specs, b1_in_cassels_ker=False):
    print(f"\n{'='*70}")
    print(f"PRIME SATURATION & TORSION CERTIFICATION FOR {name}")
    print(f"{'='*70}")
    t0 = time.time()

    # 1. Trivial torsion
    tors_witnesses = []
    g_tors = 0
    for p in range(7, 50):
        if not isprime(p) or p in bad_primes:
            continue
        ord_J = jac_order_mod_p(f_coeffs, p)
        tors_witnesses.append({"p": p, "ord_J": ord_J})
        g_tors = math.gcd(g_tors, ord_J)
        if g_tors == 1 and len(tors_witnesses) >= 2:
            break
    assert g_tors == 1
    print(f"  Torsion trivial CERTIFIED: {tors_witnesses}, gcd = {g_tors}")

    # Precompute ord_J for primes up to 350 once
    prime_orders = []
    for p in range(7, 350, 2):
        if isprime(p) and p not in bad_primes:
            prime_orders.append((p, jac_order_mod_p(f_coeffs, p)))

    sat_certs = {}
    for ell in (2, 3, 5):
        target_rk = 3 if (ell == 2 and b1_in_cassels_ker) else 4
        witnesses = []
        rows = []
        for p, ord_J in prime_orders:
            if ord_J % ell == 0 and ord_J % (ell * ell) != 0:
                cof = ord_J // ell
                f_mod = [c % p for c in f_coeffs]
                Hp = make_Hp_mod_p(hp_rats, p)
                Hm = [(-c) % p for c in Hp]
                B_p = reduce_basis_mod_p(basis_specs, f_mod, Hp, Hm, p)
                imgs = [div_mul_p(cof, Bp, f_mod, Hp, Hm, p) for Bp in B_p]
                for im in imgs:
                    assert div_mul_p(ell, im, f_mod, Hp, Hm, p) == div_zero_p()
                g_ell = next((im for im in imgs if im != div_zero_p()), None)
                if g_ell is not None:
                    pows = {div_zero_p(): 0}
                    cur = div_zero_p()
                    for k in range(1, ell):
                        cur = div_add_p(cur, g_ell, f_mod, Hp, Hm, p)
                        pows[cur] = k
                    row = [pows[im] for im in imgs]
                    if f_ell_rank(rows + [row], ell) > f_ell_rank(rows, ell):
                        rows.append(row)
                        witnesses.append({"p": p, "ord_J": ord_J, "cofactor": cof, "row_F_ell": row})
                        if f_ell_rank(rows, ell) == target_rk:
                            break
        rk = f_ell_rank(rows, ell)
        assert rk == target_rk, f"Failed {ell}-sat on {name}: got rank {rk}, expected {target_rk}"
        extra = {}
        if ell == 2 and b1_in_cassels_ker:
            # Verify B1 column is all 0 and submatrix on B2, B3, B4 has rank 3, then attach algebraic B1 non-divisibility
            assert all(w["row_F_ell"][0] == 0 for w in witnesses)
            extra["b1_non_divisibility_proof"] = prove_inf_not_divisible_by_2_h2()
            print(f"  2-saturation CERTIFIED (rank 3/3 on <B2,B3,B4> at {[w['p'] for w in witnesses]} + algebraic B1 notin 2J)")
        else:
            print(f"  {ell}-saturation CERTIFIED (rank 4/4 over F_{ell}): primes = {[w['p'] for w in witnesses]}")
        sat_certs[str(ell)] = {
            "ell": ell,
            "rank_F_ell": rk,
            "witnesses": witnesses,
            "certified": True,
            **extra,
        }

    return {
        "curve": name,
        "torsion_trivial": True,
        "torsion_witnesses": tors_witnesses,
        "prime_saturation": sat_certs,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    h2_hp = [(-2002, 243), (-128, 27), (16, 3), (3, 1)]
    h2_basis = [
        ("inf", None),
        ("pt", (2, 30)),
        ("pt", (-1, 9)),
        ("pt", (1, 3)),
    ]
    c_h2 = certify_curve_saturation("H_2", [36, 32, 0, -100, 0, 32, 9], {2, 3, 5, 509}, h2_hp, h2_basis, b1_in_cassels_ker=True)

    h43_hp = [(-56516, 2187), (-512, 81), (32, 3), (9, 1)]
    h43_basis = [
        ("deg2", ([-4, -2, 5], [(4, 3), (56, 3), (-32, 3), (-9, 1)])),
        ("pt", (-2, 60)),
        ("pt", (-1, 21)),
        ("pt", (2, 84)),
    ]
    c_h43 = certify_curve_saturation("H_{4/3}", [144, 192, 0, -600, 0, 192, 81], {2, 3, 5, 7, 181}, h43_hp, h43_basis, b1_in_cassels_ker=False)

    out_path = os.path.join(SCRIPT_DIR, "ab5_step1b_prime_saturation_cert.json")
    with open(out_path, "w") as f:
        json.dump({"H_2": c_h2, "H_{4/3}": c_h43}, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
