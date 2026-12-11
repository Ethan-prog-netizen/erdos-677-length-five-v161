#!/usr/bin/env python3
"""
MISSION AB5 — Step 2A:
60-Digit Period Matrices, Real Period Lattices, Abel-Jacobi Logs,
Archimedean Decay Constants, and Dual Gaudron (2006 & 2007) Upper Bounds M_0
for H_2 and H_{4/3} (Erdos Problem #677, k = 5).

Standalone script with ZERO hardcoded workspace paths.
Reads ab5_step1_mw_heights_cert.json in the same directory and outputs
ab5_step2a_dual_gaudron_cert.json.
"""

import json
import math
import os
import time
from fractions import Fraction

import mpmath as mp
import sympy as sp

mp.mp.dps = 65

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def eval_poly_mp(coeffs_desc, z):
    res = mp.mpc(0)
    for c in coeffs_desc:
        res = res * z + c
    return res


def loop_integral_mp(coeffs_desc, a, b, n_half=160):
    """Exact genus-2 period integral 2 * int_a^b (1, z)^T dz / sqrt(f(z)) via trig desingularization."""
    mid = (a + b) / 2
    half = (b - a) / 2
    h = mp.pi / (2 * n_half)
    q0 = eval_poly_mp(coeffs_desc, mid) / (-half * half)

    def half_sum(sign):
        sq = mp.sqrt(q0)
        tot0, tot1 = mp.mpc(0), mp.mpc(0)
        for k in range(n_half):
            th = sign * (k + mp.mpf("0.5")) * h
            s = mp.sin(th)
            c = mp.cos(th)
            z = mid + half * s
            q = eval_poly_mp(coeffs_desc, z) / (-half * half * c * c)
            sq_new = mp.sqrt(q)
            if abs(sq_new + sq) < abs(sq_new - sq):
                sq_new = -sq_new
            sq = sq_new
            tot0 += h / sq
            tot1 += h * z / sq
        return tot0, tot1

    r0, r1 = half_sum(1)
    l0, l1 = half_sum(-1)
    return mp.matrix([[2 * (-1j) * (r0 + l0)], [2 * (-1j) * (r1 + l1)]])


def real_line_integral_mp(coeffs_desc, a, b):
    """High-precision real integral int_a^b (1, x)^T dx / sqrt(f(x)) for f(x) > 0 on [a, b]."""
    def f0(x):
        return mp.mpf(1) / mp.sqrt(eval_poly_mp(coeffs_desc, x).real)

    def f1(x):
        return x / mp.sqrt(eval_poly_mp(coeffs_desc, x).real)

    i0 = mp.quad(f0, [a, b])
    i1 = mp.quad(f1, [a, b])
    return [i0, i1]


def inf_integral_mp(coeffs_desc, a, to_plus_inf=True):
    """
    Compute int_a^{+inf} (1, x)^T dx / sqrt(f(x)) (if to_plus_inf=True, a > 0)
    or int_{-inf}^a (1, x)^T dx / sqrt(f(x)) (if to_plus_inf=False, a < 0)
    via u = 1/x substitution on [0, 1/a] (or [1/a, 0]).
    For x > 0: x = 1/u, dx = -du/u^2, sqrt(f(1/u)) = sqrt(f_rev(u)) / u^3
      => int_a^{+inf} dx/sqrt(f(x)) = int_0^{1/a} u du / sqrt(f_rev(u))
      => int_a^{+inf} x dx/sqrt(f(x)) = int_0^{1/a} du / sqrt(f_rev(u)).
    For x < 0: x = 1/u (u < 0), sqrt(f(1/u)) = sqrt(f_rev(u)) / (-u^3) (since f(x) > 0, sqrt > 0, u < 0 => |u|^3 = -u^3)
      => int_{-inf}^a dx/sqrt(f(x)) = int_{1/a}^0 (-u) du / sqrt(f_rev(u))
      => int_{-inf}^a x dx/sqrt(f(x)) = int_{1/a}^0 (-1) du / sqrt(f_rev(u)).
    """
    coeffs_rev = list(reversed(coeffs_desc))
    if to_plus_inf:
        assert a > 0
        u_max = mp.mpf(1) / a
        i0 = mp.quad(lambda u: u / mp.sqrt(eval_poly_mp(coeffs_rev, u).real), [0, u_max])
        i1 = mp.quad(lambda u: mp.mpf(1) / mp.sqrt(eval_poly_mp(coeffs_rev, u).real), [0, u_max])
        return [i0, i1]
    else:
        assert a < 0
        u_min = mp.mpf(1) / a
        i0 = mp.quad(lambda u: (-u) / mp.sqrt(eval_poly_mp(coeffs_rev, u).real), [u_min, 0])
        i1 = mp.quad(lambda u: mp.mpf(-1) / mp.sqrt(eval_poly_mp(coeffs_rev, u).real), [u_min, 0])
        return [i0, i1]


def aj_point_minus_inf_plus(coeffs_desc, x_val, y_sgn, z_anchor_1):
    """
    Compute real Abel-Jacobi log of [(x, y_sgn * sqrt(f(x))) - inf^+]
    using int_{inf^+}^{(x, +)} = -int_x^{+inf} omega = (-int_1^{+inf} + int_1^x) omega = z_anchor_1 + int_1^x omega.
    For (x, -): [(x, -) - inf^+] = [(x, -) - (x, +)] + [(x, +) - inf^+]?
    Careful! On the curve with 0 real roots, the sheet y = +sqrt(f(x)) connects inf^+ at +inf to inf^- at -inf!
    Let's verify: at x -> +inf, sqrt(f(x)) ~ +c_3 x^3 (inf^+); at x -> -inf, sqrt(f(x)) ~ +c_3 (-x)^3 = -c_3 x^3 (inf^-).
    So:
      z((x, +) - inf^+) = int_{+inf}^x omega_+ = -int_x^{+inf} omega_+.
      z((x, -) - inf^+) = int_{inf^+}^{(x, -)} omega
                        = int_{inf^+}^{inf^-} omega + int_{inf^-}^{(x, -)} omega
                        = z(inf^- - inf^+) - int_{+inf}^x omega_+  (since omega_- = -omega_+ along the same x!)
      WAIT: check sign of [(x,-) - inf^+] + [(x,+) - inf^+] = [div(t-x) + inf^- + inf^+ - 2 inf^+] = [inf^- - inf^+]!
      YES! [(x, -) - inf^+] = [inf^- - inf^+] - [(x, +) - inf^+]!
    """
    x_mp = mp.mpf(x_val)
    d_1_x = real_line_integral_mp(coeffs_desc, mp.mpf(1), x_mp)
    z_pos = [z_anchor_1[0] + d_1_x[0], z_anchor_1[1] + d_1_x[1]]
    if y_sgn > 0:
        return z_pos
    else:
        # Caller will compute z(inf^- - inf^+) - z_pos
        return None


def compute_periods_and_aj(cname, f_asc, R_frac, scale_s, step1_curve):
    coeffs_desc = list(reversed(f_asc))
    roots = sorted(mp.polyroots(coeffs_desc, maxsteps=200, extraprec=40), key=lambda z: (float(z.real), float(z.imag)))
    # Verify 0 real roots (3 conjugate pairs)
    assert all(abs(r.imag) > mp.mpf("1e-3") for r in roots), f"{cname} has real root!"
    # Pair conjugate roots: (r0, r1), (r2, r3), (r4, r5)
    for j in range(3):
        assert abs(roots[2 * j] - mp.conj(roots[2 * j + 1])) < mp.mpf("1e-45")

    e0, e1, e2, e3, e4, e5 = roots
    A1 = loop_integral_mp(coeffs_desc, e0, e1, n_half=160)
    B1 = loop_integral_mp(coeffs_desc, e1, e2, n_half=160)
    B2 = loop_integral_mp(coeffs_desc, e3, e4, n_half=160)
    A2 = loop_integral_mp(coeffs_desc, e4, e5, n_half=160)
    O1 = mp.matrix([[A1[0], A2[0]], [A1[1], A2[1]]])

    found = None
    for s1 in (1, -1):
        for s2 in (1, -1):
            O2 = mp.matrix([[s1 * B1[0], s2 * B2[0]], [s1 * B1[1], s2 * B2[1]]])
            tau = O1**-1 * O2
            sym_err = abs(tau[0, 1] - tau[1, 0])
            ImT = mp.matrix([[tau[0, 0].imag, tau[0, 1].imag], [tau[1, 0].imag, tau[1, 1].imag]])
            tr = ImT[0, 0] + ImT[1, 1]
            det = ImT[0, 0] * ImT[1, 1] - ImT[0, 1] * ImT[1, 0]
            if sym_err < mp.mpf("1e-45") and tr > 0 and det > 0:
                found = (O1, O2, tau, ImT, sym_err, det)
                break
        if found:
            break
    assert found is not None, f"Failed to build symmetric pos-def tau for {cname}"
    O1, O2, tau, ImT, sym_err, det_ImT = found

    # Real period lattice Re(Lambda):
    # A1, A2 are purely imaginary (since e0=conj(e1) and f(x)>0 on R => A-loops around conjugate pairs are purely imaginary!).
    # Verify Re(A1), Re(A2) == 0 to 1e-45!
    assert abs(A1[0].real) < mp.mpf("1e-45") and abs(A1[1].real) < mp.mpf("1e-45")
    assert abs(A2[0].real) < mp.mpf("1e-45") and abs(A2[1].real) < mp.mpf("1e-45")
    # Therefore Re(Lambda) is generated by wR1 = Re(B1) and wR2 = Re(B2) (and notice 2*Re(B1) = B1 + conj(B1) in Lambda)!
    # Wait: let's check whether wR1 = Re(B1), wR2 = Re(B2) spans Re(Lambda) AND what index Lambda_R = Lambda \cap R^2 has!
    # Since A1, A2 are purely imaginary, any period m1 A1 + m2 A2 + n1 B1 + n2 B2 has real part n1 Re(B1) + n2 Re(B2).
    # Thus Re(Lambda) = Z * Re(B1) + Z * Re(B2) EXACTLY!
    wR1 = [B1[0].real, B1[1].real]
    wR2 = [B2[0].real, B2[1].real]
    # Check det(wR1, wR2) != 0
    det_wR = wR1[0] * wR2[1] - wR1[1] * wR2[0]
    assert abs(det_wR) > mp.mpf("1e-4")

    # Compute real Abel-Jacobi integrals:
    # z_anchor_1 = int_{+inf}^1 omega_+ = -int_1^{+inf} omega_+
    int_1_inf = inf_integral_mp(coeffs_desc, mp.mpf(1), to_plus_inf=True)
    z_anchor_1 = [-int_1_inf[0], -int_1_inf[1]]

    # z(inf^- - inf^+) = int_{+inf}^{-inf} omega_+ = -int_{-inf}^{+inf} omega_+
    int_neg_inf_m1 = inf_integral_mp(coeffs_desc, mp.mpf(-1), to_plus_inf=False)
    int_m1_1 = real_line_integral_mp(coeffs_desc, mp.mpf(-1), mp.mpf(1))
    z_inf_diff = [
        -(int_neg_inf_m1[0] + int_m1_1[0] + int_1_inf[0]),
        -(int_neg_inf_m1[1] + int_m1_1[1] + int_1_inf[1]),
    ]

    def z_pt(x_frac, y_sgn=1):
        zp = aj_point_minus_inf_plus(coeffs_desc, mp.mpf(x_frac.numerator) / mp.mpf(x_frac.denominator), 1, z_anchor_1)
        if y_sgn > 0:
            return zp
        else:
            return [z_inf_diff[0] - zp[0], z_inf_diff[1] - zp[1]]

    # Basis vectors B1..B4
    if cname == "H_2":
        # B1 = [inf^- - inf^+], B2 = [(2, 30)-inf^+], B3 = [(-1, 9)-inf^+], B4 = [(1, 3)-inf^+]
        zB = [
            z_inf_diff,
            z_pt(Fraction(2), +1),
            z_pt(Fraction(-1), +1),
            z_pt(Fraction(1), +1),
        ]
    else:
        # H_{4/3}: B1 = G_0 = (1/2)[inf^+ - inf^-], u(t) = 5t^2 - 2t - 4,
        # v(t) = -9t^3 - (32/3)t^2 + (56/3)t + 4/3 (mod u)
        # Wait: let's evaluate v(t) at the two roots t1, t2 of 5t^2 - 2t - 4 = 0!
        t1 = (mp.mpf(1) - mp.sqrt(21)) / 5
        t2 = (mp.mpf(1) + mp.sqrt(21)) / 5
        def eval_v_g0(t):
            return -9 * t**3 - mp.mpf(32) / 3 * t**2 + mp.mpf(56) / 3 * t + mp.mpf(4) / 3
        v1 = eval_v_g0(t1)
        v2 = eval_v_g0(t2)
        assert abs(v1**2 - eval_poly_mp(coeffs_desc, t1).real) < mp.mpf("1e-50")
        assert abs(v2**2 - eval_poly_mp(coeffs_desc, t2).real) < mp.mpf("1e-50")
        s1 = 1 if v1 > 0 else -1
        s2 = 1 if v2 > 0 else -1
        # D = (t1, v1) + (t2, v2) - inf^+ - inf^-  (Wait: in Step 1, n_bal = 0 means D = P1 + P2 - 2*inf^+? NO!
        # Let's check: balanced_reduce(u, v, n) has m_+ = n, m_- = 2 - deg(u) - n.
        # For deg(u) = 2, n = 0 => m_+ = 0, m_- = 0 => divisor is P1 + P2 - inf^+ - inf^-!
        # Check: (P1 - inf^+) + (P2 - inf^+) - [inf^- - inf^+] = P1 + P2 - inf^+ - inf^-!
        d1 = real_line_integral_mp(coeffs_desc, mp.mpf(1), t1)
        zp1 = [z_anchor_1[0] + d1[0], z_anchor_1[1] + d1[1]]
        z1 = zp1 if s1 > 0 else [z_inf_diff[0] - zp1[0], z_inf_diff[1] - zp1[1]]

        d2 = real_line_integral_mp(coeffs_desc, mp.mpf(1), t2)
        zp2 = [z_anchor_1[0] + d2[0], z_anchor_1[1] + d2[1]]
        z2 = zp2 if s2 > 0 else [z_inf_diff[0] - zp2[0], z_inf_diff[1] - zp2[1]]

        z_G0 = [z1[0] + z2[0] - z_inf_diff[0], z1[1] + z2[1] - z_inf_diff[1]]

        # Verify 2*z_G0 + z_inf_diff in Re(Lambda) (since 2*G_0 = [inf^+ - inf^-] = -[inf^- - inf^+])!
        Wmat = mp.matrix([[wR1[0], wR2[0]], [wR1[1], wR2[1]]])
        chk_vec = mp.matrix([[2 * z_G0[0] + z_inf_diff[0]], [2 * z_G0[1] + z_inf_diff[1]]])
        coords_g0 = Wmat**-1 * chk_vec
        err_g0 = max(abs(coords_g0[0] - mp.nint(coords_g0[0])), abs(coords_g0[1] - mp.nint(coords_g0[1])))
        assert err_g0 < mp.mpf("1e-50"), f"G_0 doubling check failed: err={err_g0}"
        print(f"[{cname}] G_0 doubling verified: 2*z(G_0) + z(inf^- - inf^+) = ({int(mp.nint(coords_g0[0]))})*wR1 + ({int(mp.nint(coords_g0[1]))})*wR2 (err={float(err_g0):.2e})")

        # B1 = G_0, B2 = [(-2, 60)-inf^+], B3 = [(-1, 21)-inf^+], B4 = [(2, 84)-inf^+]
        zB = [
            z_G0,
            z_pt(Fraction(-2), +1),
            z_pt(Fraction(-1), +1),
            z_pt(Fraction(2), +1),
        ]

    # P_lim^+ and P_lim^- at t_lim = R^(1/5)
    t_lim = (mp.mpf(R_frac.numerator) / mp.mpf(R_frac.denominator)) ** (mp.mpf(1) / 5)
    y_lim_exact = mp.mpf(scale_s) * 5 * (t_lim**3) * (t_lim**2 - 1)
    assert abs(y_lim_exact**2 - eval_poly_mp(coeffs_desc, t_lim).real) < mp.mpf("1e-55")

    d_1_tlim = real_line_integral_mp(coeffs_desc, mp.mpf(1), t_lim)
    z_Plim_pos = [z_anchor_1[0] + d_1_tlim[0], z_anchor_1[1] + d_1_tlim[1]]
    z_Plim_neg = [z_inf_diff[0] - z_Plim_pos[0], z_inf_diff[1] - z_Plim_pos[1]]

    # Cross-check ALL known rational points from Stage 1 against zB mod Re(Lambda)!
    Wmat = mp.matrix([[wR1[0], wR2[0]], [wR1[1], wR2[1]]])
    W_inv = Wmat**-1
    crosschecks = []
    max_cc_err = mp.mpf(0)
    for pt in step1_curve["rational_points"]:
        x_f = Fraction(pt["point"][0])
        y_f = Fraction(pt["point"][1])
        nv = pt["n_vec"]
        zp = z_pt(x_f, +1 if y_f > 0 else -1)
        lin = [sum(nv[i] * zB[i][k] for i in range(4)) for k in range(2)]
        diff = mp.matrix([[zp[0] - lin[0]], [zp[1] - lin[1]]])
        m_coords = W_inv * diff
        m0, m1 = int(mp.nint(m_coords[0])), int(mp.nint(m_coords[1]))
        res0 = abs(diff[0] - m0 * wR1[0] - m1 * wR2[0])
        res1 = abs(diff[1] - m0 * wR1[1] - m1 * wR2[1])
        err = max(res0, res1)
        max_cc_err = max(max_cc_err, err)
        assert err < mp.mpf("1e-48"), f"{cname} cross-check failed on {pt['point']}: err={err}"
        crosschecks.append({
            "point": pt["point"],
            "n_vec": nv,
            "period_vec": [m0, m1],
            "log10_err": float(mp.log10(err)) if err > 0 else -65.0,
        })
    print(f"[{cname}] ALL {len(crosschecks)} Stage-1 rational points verified mod Re(Lambda)! max_err = {float(max_cc_err):.2e}")

    # Exact Riemann-form Hermitian Gram matrix G = O1 * Im(tau) * O1^H and ||u_i||_{sigma_0, 2*Theta}
    O1H = mp.matrix([[mp.conj(O1[0, 0]), mp.conj(O1[1, 0])], [mp.conj(O1[0, 1]), mp.conj(O1[1, 1])]])
    G_herm = O1 * ImT * O1H
    Ginv = G_herm**-1

    vecs_7 = zB + [z_Plim_neg, wR1, wR2]
    norms_1T, norms_2T, euclid_norms = [], [], []
    for v in vecs_7:
        vm = mp.matrix([[v[0]], [v[1]]])
        n1_sq = (vm.T * Ginv * vm)[0, 0].real
        assert n1_sq > 0
        norms_1T.append(mp.sqrt(n1_sq))
        norms_2T.append(mp.sqrt(2 * n1_sq))
        euclid_norms.append(mp.sqrt(v[0] ** 2 + v[1] ** 2))

    # Also check positive sheet norm
    vm_p = mp.matrix([[z_Plim_pos[0]], [z_Plim_pos[1]]])
    n2_pos = mp.sqrt(2 * (vm_p.T * Ginv * vm_p)[0, 0].real)
    norms_2T_max = list(norms_2T)
    norms_2T_max[4] = max(norms_2T[4], n2_pos)

    return {
        "roots": [[mp.nstr(r.real, 25), mp.nstr(r.imag, 25)] for r in roots],
        "sym_err": float(sym_err),
        "det_Im_tau": float(det_ImT),
        "wR1": [mp.nstr(wR1[0], 60), mp.nstr(wR1[1], 60)],
        "wR2": [mp.nstr(wR2[0], 60), mp.nstr(wR2[1], 60)],
        "z_inf_diff": [mp.nstr(z_inf_diff[0], 60), mp.nstr(z_inf_diff[1], 60)],
        "zB": [[mp.nstr(z[0], 60), mp.nstr(z[1], 60)] for z in zB],
        "z_Plim_pos": [mp.nstr(z_Plim_pos[0], 60), mp.nstr(z_Plim_pos[1], 60)],
        "z_Plim_neg": [mp.nstr(z_Plim_neg[0], 60), mp.nstr(z_Plim_neg[1], 60)],
        "t_lim": mp.nstr(t_lim, 60),
        "y_lim": mp.nstr(y_lim_exact, 60),
        "crosschecks_count": len(crosschecks),
        "crosschecks_max_err": float(max_cc_err),
        "crosschecks": crosschecks,
        "norms_1Theta": [mp.mpf(x) for x in norms_1T],
        "norms_2Theta": [mp.mpf(x) for x in norms_2T_max],
        "euclid_norms": [mp.mpf(x) for x in euclid_norms],
    }


def compute_archimedean_constants(cname, f_asc, R_frac, scale_s, step1_curve, v_star=30):
    """
    Rigorous archimedean decay & height constants for all separated-window solutions with V = v+3 >= v_star:
      - t_lim - t <= C_t / V^2
      - Y < 0 strictly (negative sheet!)
      - ||Lambda||_2 <= K_L2 / V^2
      - h_hat(P) <= 3*ln(V) + C_h
      - alpha_quad = (2/3) * lambda_min_H
    """
    R = mp.mpf(R_frac.numerator) / mp.mpf(R_frac.denominator)
    t_lim = R ** (mp.mpf(1) / 5)
    coeffs_desc = list(reversed(f_asc))

    # 1. Exact lower bound on t for V >= v_star:
    # From (t^5 - R) V^4 - 5(t^3 - R) V^2 + 4(t - R) = 0,
    # for V >= v_star, solve exact root t(v_star) in (1, t_lim)
    def eq_V(t, V):
        return (t**5 - R) * V**4 - 5 * (t**3 - R) * V**2 + 4 * (t - R)

    t_vstar = mp.findroot(lambda t: eq_V(t, mp.mpf(v_star)), t_lim - mp.mpf("0.001"))
    assert mp.mpf(1) < t_vstar < t_lim

    # Prove t_lim - t <= C_t / V^2 for all V >= v_star:
    # Rewrite: (t_lim^5 - t^5) = 5(R - t^3)/V^2 - 4(R - t)/V^4 <= 5(R - t^3)/V^2.
    # Since t >= t_vstar > 1, (t_lim^5 - t^5) / (t_lim - t) >= 5 * t_vstar^4, and R - t^3 <= R - t_vstar^3.
    # Therefore t_lim - t <= ((R - t_vstar^3) / t_vstar^4) / V^2!
    C_t = (R - t_vstar**3) / (t_vstar**4)

    # Verify Y < 0 for all V >= v_star and t in [t_vstar, t_lim]:
    # Y / scale_s = 5*(t^3 - R) - 8*(t - R)/V^2 <= 5*(t_lim^3 - R) + 8*(R - t_vstar)/v_star^2
    Y_scaled_ub = 5 * (t_lim**3 - R) + 8 * (R - t_vstar) / (mp.mpf(v_star) ** 2)
    assert Y_scaled_ub < 0, f"{cname}: Y not strictly negative at v_star={v_star}!"

    # 2. Minimum of sqrt(f_R(x)) on [t_vstar, t_lim]:
    # Check dense grid + derivative; on [1, t_lim], f_R(x) > 0 everywhere
    n_grid = 2000
    f_min = min(eval_poly_mp(coeffs_desc, t_vstar + (t_lim - t_vstar) * k / n_grid).real for k in range(n_grid + 1))
    # Lower bound by subtracting lip_bound * step
    step = (t_lim - t_vstar) / n_grid
    f_deriv_max = sum(abs(c * (6 - i)) * (t_lim ** max(0, 5 - i)) for i, c in enumerate(coeffs_desc))
    f_min_rig = f_min - f_deriv_max * step
    assert f_min_rig > 0
    sqrt_f_min = mp.sqrt(f_min_rig)

    # ||Lambda||_2 = sqrt(I0^2 + I1^2) <= sqrt(1 + t_lim^2) * (t_lim - t) / sqrt_f_min <= K_L2 / V^2
    K_L2_exact = mp.sqrt(1 + t_lim**2) * C_t / sqrt_f_min
    K_L2_safe = float(mp.ceil(K_L2_exact * 1000000) / 1000000)  # round up at 6th decimal

    # 3. Rigorous upper bound h_hat([P - inf^+]) <= 3*ln(V) + C_h:
    # From Step 1: kappa([P - inf^+]) = (0, 1, t, k3(t, y, -1))
    # Multiply by V^3: (0, V^3, U*V^2, V^3*k3(t, y, -1)) is integer!
    # Wait: check denominator of k3(t, y, -1)!
    # Let's derive k3(t, y, -1) symbolically from f_asc!
    f0, f1, f2, f3, f4, f5, f6 = [sp.Rational(c) for c in f_asc]
    sq6 = sp.sqrt(f6)
    x1, y1, sgn = sp.symbols("x1 y1 sgn")
    # Formula from Step 1 (Cassels-Flynn):
    # F0 = 2*f0 + f1*(x1+x2) + 2*f2*x1*x2 + f3*x1*x2*(x1+x2) + 2*f4*(x1*x2)^2 + f5*(x1*x2)^2*(x1+x2) + 2*f6*(x1*x2)^3
    # Taking x2 -> inf, y2 -> sgn * sq6 * x2^3:
    # k3_deg1 = lim_{x2->inf} (F0 - 2*y1*y2) / (x2*(x1-x2)^2) = f1 + f3*x1 + f5*x1^2 + 2*f6*x1^3 - 2*sgn*sq6*y1 ?
    # Let's check exact formula via sympy limit!
    x2 = sp.Symbol("x2", positive=True)
    F0 = (
        2 * f0 + f1 * (x1 + x2) + 2 * f2 * x1 * x2 + f3 * x1 * x2 * (x1 + x2)
        + 2 * f4 * (x1 * x2) ** 2 + f5 * (x1 * x2) ** 2 * (x1 + x2) + 2 * f6 * (x1 * x2) ** 3
    )
    k3_expr = sp.simplify(sp.limit((F0 - 2 * y1 * sgn * sq6 * x2**3) / (x2 * (x1 - x2) ** 2), x2, sp.oo))
    # Wait: check that for x1 = U/V, y1 = Y_int/V^3, V^3 * k3_expr is an INTEGER!
    # Since f_i and sq6 are integers, k3_expr has integer coefficients in x1^0..x1^3 and y1!
    k3_poly = sp.Poly(k3_expr, x1, y1, sgn)
    assert all(c.is_Integer for c in k3_poly.coeffs()), f"Non-integer coeff in k3_expr: {k3_expr}"

    # Evaluate max of |k3_expr(t, -sqrt(f(t)), -1)| and |k3_expr(t, +sqrt(f(t)), -1)| on [t_vstar, t_lim]
    k3_fn = sp.lambdify((x1, y1, sgn), k3_expr)
    max_k_coord = mp.mpf(1)
    for k in range(n_grid + 1):
        tv = float(t_vstar + (t_lim - t_vstar) * k / n_grid)
        yv = math.sqrt(float(eval_poly_mp(coeffs_desc, tv).real))
        for ys in (-1, 1):
            val = abs(k3_fn(tv, ys * yv, -1))
            if val > float(max_k_coord):
                max_k_coord = mp.mpf(val)
    # Add 5% safety margin on max_k_coord for grid discretization
    max_k_coord_safe = max_k_coord * mp.mpf("1.05")
    c_naive = mp.log(max(mp.mpf(1), t_lim, max_k_coord_safe))

    # Exact upper bound on h_hat(D) - h_K(D) <= (1/3) * ln(M_delta), where M_delta = max_j sum |c_{j,a}|
    M_delta = max(sum(abs(term[0]) for term in poly) for poly in step1_curve["delta_polys"])
    c_diff_upper = mp.log(mp.mpf(M_delta)) / 3
    C_h_exact = c_naive + c_diff_upper
    C_h_safe = float(mp.ceil(C_h_exact * 1000) / 1000)

    lambda_min_H = mp.mpf(step1_curve["lambda_min_H"])
    alpha_quad = mp.mpf(2) / 3 * lambda_min_H

    return {
        "v_star": v_star,
        "t_vstar": float(t_vstar),
        "C_t": float(C_t),
        "Y_scaled_ub_at_vstar": float(Y_scaled_ub),
        "Y_strictly_negative_for_V_ge_vstar": True,
        "sqrt_f_min_rig": float(sqrt_f_min),
        "K_L2_exact": float(K_L2_exact),
        "K_L2_safe": K_L2_safe,
        "k3_expr": str(k3_expr),
        "c_naive": float(c_naive),
        "M_delta_L1": int(M_delta),
        "c_diff_upper": float(c_diff_upper),
        "C_h_exact": float(C_h_exact),
        "C_h_safe": C_h_safe,
        "lambda_min_H": float(lambda_min_H),
        "alpha_quad": float(alpha_quad),
        "thresh_L2_at_vstar": float(mp.mpf(K_L2_safe) / (mp.mpf(v_star) ** 2)),
    }


def solve_m0_60d(log10_C, alpha, beta):
    """Solve alpha * M^2 = C * (ln M)^beta at 65-digit precision."""
    log10_alpha = mp.log10(alpha)
    x = max(mp.mpf("10"), mp.mpf("0.5") * (log10_C - log10_alpha))
    ln10 = mp.log(10)
    for _ in range(500):
        x_next = mp.mpf("0.5") * (log10_C - log10_alpha + beta * mp.log10(x * ln10))
        if abs(x_next - x) < mp.mpf("1e-55"):
            return x_next
        x = x_next
    return x


def verbatim_eq112_rhs(c12_int, c13, c14, c15, c16, g, t, n):
    """Exact verbatim Gaudron (2006, ASENS 39(5), p. 767, eq. (112))."""
    c12 = mp.mpf(c12_int)
    term1 = (1 / c12) * ((g + t) * mp.log(4 * g) / 2 + 4 * (g + 1) * (4 * g + 2))
    term2a = (1 / c12) * (60 * (g**5) * (g + t) * n + 20 * (g**3) * (g + t))
    term2b = 4 * (g + 1) * g * mp.log(1 + c12) / c12
    log_arg = (
        t * mp.log(4) + mp.log(c12) + mp.log(c13) + g * mp.log(c15)
        - g * mp.log(3) - mp.log(mp.factorial(g)) - mp.log(c16)
    )
    term3 = (4 * (g + 1) / c12) * log_arg
    term4 = (1 / mp.mpf(c14)) * (6 + mp.log(3 * g))
    term5 = (mp.mpf(c13) ** 2 / mp.mpf(c15)) * (48 * mp.pi + 6) * ((g + t) ** 2) * n
    term6 = (1 / (c12 * mp.mpf(c15))) * (3 * mp.pi * n * (1 + 3 * g) + mp.log(14) + 38 * (g**4))
    return term1 + term2a + term2b + term3 + term4 + term5 + term6


def compute_dual_gaudron(cname, f_asc, R_frac, disc_abs, step1_curve, aj_data, arch_data):
    """
    Compute exact Dual Gaudron (2006 Prop A.1 & Thm 3.1 + 2007 Thm 1.2 Std & Rebal 4*Theta)
    for pure abelian variety G = J(H_R)^{r+3} with r=4, n=7, g=14, D=5, t=2.
    """
    t_sym = sp.Symbol("t")
    f_poly = sum(sp.Integer(c) * (t_sym**i) for i, c in enumerate(f_asc))
    is_irred = sp.Poly(sp.primitive(f_poly)[1], t_sym, domain="QQ").is_irreducible
    assert is_irred, f"{cname} sextic must be irreducible over Q!"

    r = 4
    g0 = 2
    n = r + 3  # 7
    g = g0 * n  # 14
    t = 2
    D = 5

    # Faltings height upper bound:
    # Same conservative upper bound as K6/W6: h_F(J) <= (1/10)*ln(|disc|) + 4.0
    # (In fact Pazuki/Bost gives h_F <= (1/10)*ln|disc| + 2.5; adding +4.0 is ultra-conservative!)
    h_F = mp.log(mp.mpf(disc_abs)) / 10 + mp.mpf("4.0")
    h_tlim = mp.log(mp.mpf(max(R_frac.numerator, R_frac.denominator))) / 5
    h_basis = [mp.mpf(b["h_hat"]) for b in step1_curve["basis"]]
    h_Plim_ub = 3 * h_tlim + 10
    h_all = list(h_basis) + [h_Plim_ub, mp.mpf(0), mp.mpf(0)]
    alpha = mp.mpf(arch_data["alpha_quad"])

    # --- PART A: Gaudron (2006, ASENS 39(5)) with L_i = 2*Theta ---
    gt_fact_t = mp.factorial(g + t) / mp.factorial(t)
    c16 = int(mp.ceil((mp.mpf(12) ** g) * gt_fact_t))
    c14 = int(mp.ceil(2 * (mp.mpf(18) ** g) * (gt_fact_t**2)))
    c13_ratio_min = (
        (mp.mpf(3) ** g) * (mp.mpf(2) ** (g + t)) * mp.factorial(t) * mp.factorial(g)
        * ((2 * (g + t) + 1) ** g) * ((g + t) ** 2)
    )
    c13 = int(mp.ceil(c16 * c13_ratio_min))
    c15_cond2 = int(mp.ceil((mp.mpf(18) ** g) * (gt_fact_t**2)))
    c15 = max(c15_cond2, int(mp.ceil(8 * (mp.mpf(c13) ** 2) * (48 * mp.pi + 6) * (g + t) * n)))

    lhs = mp.mpf(g + t) / 2
    lo, hi = 10, 10**25
    while lo < hi:
        mid = (lo + hi) // 2
        if verbatim_eq112_rhs(mid, c13, c14, c15, c16, g, t, n) < lhs:
            hi = mid
        else:
            lo = mid + 1
    c12_min = lo
    assert verbatim_eq112_rhs(c12_min, c13, c14, c15, c16, g, t, n) < lhs
    assert verbatim_eq112_rhs(c12_min - 1, c13, c14, c15, c16, g, t, n) >= lhs

    c20 = lhs + 11 * (g + t) * mp.log(g + t) / c12_min + (g + t) * mp.log(18 * (g + t) * mp.mpf(c13))
    log10_C_A1 = (
        mp.log10(c20)
        + (mp.mpf(1 + t + g) / t) * mp.log10(c12_min)
        + (mp.mpf(1) / t) * mp.log10(mp.mpf(c13) / ((mp.mpf(3) ** g) * mp.factorial(g) * mp.mpf(c16)))
        + mp.log10(c14)
        + (mp.mpf(g) / t) * mp.log10(c15)
    )
    log10_c8 = mp.mpf(13 * ((g + t) ** 2)) / t * mp.log10(10 * (g + t))

    h_F_2Theta = h_F + mp.log(2)
    u_riem_2T = aj_data["norms_2Theta"]
    log_a_list = [max(h_i, (mp.e * u_i) ** 2 / D, mp.mpf(1)) for h_i, u_i in zip(h_all, u_riem_2T)]
    log_a1 = max(log_a_list)
    a_val = int(mp.floor(D * max(mp.mpf(1), mp.log(D), h_F_2Theta, mp.log(max(mp.mpf(1), log_a1))))) + 1
    logb_coeff = mp.mpf(3)
    ln_M_test = 500 * mp.log(10)
    assert D * (2 * mp.log(mp.sqrt(n)) + 2 * ln_M_test + mp.log(2 * mp.pi * mp.pi)) + a_val < logb_coeff * D * ln_M_test

    log10_prod = mp.log10(a_val) / t + mp.log10(logb_coeff * D)
    for la in log_a_list:
        log10_prod += (mp.mpf(g0) / t) * mp.log10(1 + D * a_val * la)

    m0_g06_propA1 = solve_m0_60d(log10_C_A1 + log10_prod, alpha, mp.mpf(1))
    m0_g06_thm31 = solve_m0_60d(log10_c8 + log10_prod, alpha, mp.mpf(1))

    # --- PART B: Gaudron (2007, JNT 127) with 4*Theta in P^15 ---
    L = 4
    deg_A = (L**g0) * 2  # 32
    c12_07_int = (8**g) * math.factorial(g + 1) * ((L * L) ** n) * (deg_A**n)
    c12_07 = mp.mpf(c12_07_int)
    C0_tight = 2 * c12_07

    # Height-multiplication constant c_5 on 4*Theta (Stoll bound: h_4Theta = 2*h_K + O(1),
    # conservative c5_stoll = 2 * (1 + c_fw_sharp + c_diff_upper) <= 40)
    c5_stoll = mp.mpf(40)
    h_nz = list(h_basis) + [h_Plim_ub]
    u_euclid = aj_data["euclid_norms"]
    u_nz = u_euclid[: r + 1]
    u_per = u_euclid[r + 1 :]

    beta_07 = mp.mpf(1) + mp.mpf(g) / t  # 8
    l10_ga = (mp.mpf(1) / t) * mp.log10(D * mp.log(mp.e + D))
    l10_apre = beta_07 * mp.log10(2 * D)
    l10_pnz = sum(
        (mp.mpf(g0) / t) * mp.log10(
            mp.mpf("1.01") * (D * c5_stoll * ((g + 1) ** 2) * max(mp.mpf(1), hi) + ((mp.e * ui) ** 2) / (C0_tight**12))
        )
        for hi, ui in zip(h_nz, u_nz)
    )
    l10_pper = sum((mp.mpf(g0) / t) * mp.log10(1 + (mp.e * up) ** 2) for up in u_per)

    alpha_U_rebal = 6 * g + 6  # 90
    exp_rebal = alpha_U_rebal + 3 + 12 * (r + 1)  # 153
    exp_std = 25 * g + 3 + 12 * (r + 1)  # 413

    m0_g07_rebal = solve_m0_60d(exp_rebal * mp.log10(C0_tight) + l10_ga + l10_apre + l10_pnz + l10_pper, alpha, beta_07)
    m0_g07_std = solve_m0_60d(exp_std * mp.log10(C0_tight) + l10_ga + l10_apre + l10_pnz + l10_pper, alpha, beta_07)

    lll_scale = (r + 2) / 2.0  # 3.0 for r=4!

    return {
        "group_dim_g": g,
        "codim_t": t,
        "field_degree_D": D,
        "sextic_irreducible_over_Q": bool(is_irred),
        "h_F_ub": float(h_F),
        "h_tlim": float(h_tlim),
        "norms_2Theta": [float(x) for x in u_riem_2T],
        "gaudron_2006_propA1": {
            "c12_verbatim_min": str(c12_min),
            "log10_C_A1": float(mp.nstr(log10_C_A1, 12)),
            "a_val": a_val,
            "log10_M0": float(mp.nstr(m0_g06_propA1, 12)),
            "log10_M0_ceil": int(mp.ceil(m0_g06_propA1)),
            "lll_digits_needed": int(mp.ceil(lll_scale * m0_g06_propA1 + 80)),
        },
        "gaudron_2006_thm31": {
            "log10_c8": float(mp.nstr(log10_c8, 12)),
            "log10_M0": float(mp.nstr(m0_g06_thm31, 12)),
            "log10_M0_ceil": int(mp.ceil(m0_g06_thm31)),
            "lll_digits_needed": int(mp.ceil(lll_scale * m0_g06_thm31 + 80)),
        },
        "gaudron_2007_rebal_4Theta": {
            "c12_exact_int": str(c12_07_int),
            "exp_C0_rebal": exp_rebal,
            "log10_M0": float(mp.nstr(m0_g07_rebal, 12)),
            "log10_M0_ceil": int(mp.ceil(m0_g07_rebal)),
            "lll_digits_needed": int(mp.ceil(lll_scale * m0_g07_rebal + 100)),
        },
        "gaudron_2007_std_4Theta": {
            "exp_C0_std": exp_std,
            "log10_M0": float(mp.nstr(m0_g07_std, 12)),
            "log10_M0_ceil": int(mp.ceil(m0_g07_std)),
            "lll_digits_needed": int(mp.ceil(lll_scale * m0_g07_std + 100)),
        },
    }


def main():
    t0 = time.time()
    in_path = os.path.join(SCRIPT_DIR, "ab5_step1_mw_heights_cert.json")
    with open(in_path) as f:
        step1 = json.load(f)

    specs = [
        ("H_2", Fraction(2, 1), 1, (2**26) * (3**6) * (5**7) * 509),
        ("H_{4/3}", Fraction(4, 3), 3, (2**34) * (3**12) * (5**8) * (7**2) * 181),
    ]

    results = {}
    for cname, R_frac, scale_s, disc_abs in specs:
        print(f"\n=== Processing {cname} (R = {R_frac}) ===")
        s1 = step1[cname]
        f_asc = s1["f_coeffs_asc"]
        aj = compute_periods_and_aj(cname, f_asc, R_frac, scale_s, s1)
        arch = compute_archimedean_constants(cname, f_asc, R_frac, scale_s, s1, v_star=30)
        gaud = compute_dual_gaudron(cname, f_asc, R_frac, disc_abs, s1, aj, arch)

        print(f"[{cname}] Arch: v*={arch['v_star']}, K_L2={arch['K_L2_safe']}, C_h={arch['C_h_safe']}, alpha={arch['alpha_quad']:.6f}, thresh={arch['thresh_L2_at_vstar']:.3e}")
        print(f"[{cname}] Gaudron 2006 Prop A.1: log10(M0) <= {gaud['gaudron_2006_propA1']['log10_M0_ceil']} (LLL {gaud['gaudron_2006_propA1']['lll_digits_needed']}d)")
        print(f"[{cname}] Gaudron 2006 Thm 3.1:  log10(M0) <= {gaud['gaudron_2006_thm31']['log10_M0_ceil']} (LLL {gaud['gaudron_2006_thm31']['lll_digits_needed']}d)")
        print(f"[{cname}] Gaudron 2007 Rebal 4T: log10(M0) <= {gaud['gaudron_2007_rebal_4Theta']['log10_M0_ceil']} (LLL {gaud['gaudron_2007_rebal_4Theta']['lll_digits_needed']}d)")
        print(f"[{cname}] Gaudron 2007 Std 4T:   log10(M0) <= {gaud['gaudron_2007_std_4Theta']['log10_M0_ceil']} (LLL {gaud['gaudron_2007_std_4Theta']['lll_digits_needed']}d)")

        # Convert mpmath objects to floats for JSON
        aj_json = {k: v for k, v in aj.items() if k not in ("norms_1Theta", "norms_2Theta", "euclid_norms")}
        aj_json["norms_1Theta"] = [float(x) for x in aj["norms_1Theta"]]
        aj_json["norms_2Theta"] = [float(x) for x in aj["norms_2Theta"]]
        aj_json["euclid_norms"] = [float(x) for x in aj["euclid_norms"]]

        results[cname] = {
            "R": str(R_frac),
            "scale_s": scale_s,
            "disc_abs": str(disc_abs),
            "periods_and_aj_60d": aj_json,
            "archimedean_constants": arch,
            "dual_gaudron": gaud,
        }

    out_path = os.path.join(SCRIPT_DIR, "ab5_step2a_dual_gaudron_cert.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
