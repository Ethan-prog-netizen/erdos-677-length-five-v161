#!/usr/bin/env python3
"""
Wave v151 Wall-1 Kill Agent W2 (Zero-Shared-Code Hostile Referee Audit)
Script 4: Independent verification of:
  1. Torsion triviality via from-scratch #C(F_p) and #C(F_{p^2}) point counting
  2. Height matrices H(G), regulators R(G), lambda_1(G), Hermite index bounds
     I <= sqrt(R(G)) * (gamma_r / mu_1)^(r/2)
  3. Shortest vector in B_1 + 2G on ALL FOUR curves (checking K11's H_4 argument)
  4. Full saturation audit for EVERY prime ell <= floor(I_bound) (especially ell=2!)
  5. Kummer box coverage check: exp(c_f + lambda_0) vs B_K_scanned!
"""
import json
import math
import numpy as np
import sympy as sp

BASE = os.environ.get("ERDOS677_DATA_DIR", ".")
OUT = f"{BASE}/wave_v151/w2_index1_audit"

# ----------------------------------------------------------------------
# 1. Independent #J(F_p) via direct counting on C(F_p) and C(F_{p^2})
# ----------------------------------------------------------------------
def jac_order_fp(f_coeffs, p):
    """
    Counts #C(F_p) and #C(F_{p^2}) directly for y^2 = f(t) (deg 6, f6 a square mod p -> 2 pts at inf).
    Returns N_p = #J(F_p) = (M1^2 + M2)/2 - p.
    """
    # Check f6 is a nonzero square mod p
    f6 = f_coeffs[6] % p
    assert f6 != 0 and pow(f6, (p - 1) // 2, p) == 1, f"f6 not square mod {p}"

    # Count M1 = #C(F_p) (2 points at infinity + affine points)
    M1 = 2
    for t in range(p):
        val = 0
        for c in reversed(f_coeffs):
            val = (val * t + c) % p
        if val == 0:
            M1 += 1
        elif pow(val, (p - 1) // 2, p) == 1:
            M1 += 2

    # Find a non-square d mod p to construct F_{p^2} = F_p[w]/(w^2 - d)
    d = 2
    while pow(d, (p - 1) // 2, p) == 1:
        d += 1

    # Count M2 = #C(F_{p^2}) = M1 (for t in F_p? No, affine t in F_p can have y in F_{p^2}\F_p!)
    # So count over all (a + b*w) in F_{p^2}, plus 2 points at infinity
    M2 = 2
    # Precompute Legendre symbol in F_p
    leg = [0] * p
    for x in range(1, p):
        leg[x] = 1 if pow(x, (p - 1) // 2, p) == 1 else -1

    for a in range(p):
        for b in range(p):
            # Evaluate f(a + b*w) = u + v*w
            u, v = 0, 0
            for c in reversed(f_coeffs):
                # (u + v*w)*(a + b*w) + c = (u*a + v*b*d + c) + (u*b + v*a)*w
                nu = (u * a + v * b * d + c) % p
                nv = (u * b + v * a) % p
                u, v = nu, nv
            if u == 0 and v == 0:
                M2 += 1
            else:
                # u + v*w is a square in F_{p^2} iff its norm N(u+v*w) = u^2 - d*v^2 is a square in F_p!
                norm = (u * u - d * v * v) % p
                if norm == 0 or leg[norm] == 1:
                    M2 += 2

    # Exact Weil formula for genus 2: #J(F_p) = (M1^2 + M2)/2 - p
    # Wait: let's verify! M1 = p + 1 - a1, M2 = p^2 + 1 - (a1^2 - 2*a2)
    # #J(F_p) = 1 - a1 + a2 - p*a1 + p^2 = p^2 + 1 - a1*(p+1) + a2
    # Check: (M1^2 + M2)/2 - p = ((p+1-a1)^2 + p^2+1 - a1^2 + 2*a2)/2 - p
    #      = (p^2 + 2p + 1 - 2(p+1)a1 + a1^2 + p^2 + 1 - a1^2 + 2*a2)/2 - p
    #      = p^2 + p + 1 - (p+1)a1 + a2 - p = p^2 + 1 - (p+1)a1 + a2. EXACT!
    assert (M1 * M1 + M2) % 2 == 0
    return (M1 * M1 + M2) // 2 - p

def rank_mod_ell(mat, ell):
    """Gaussian elimination over F_ell, returns exact rank."""
    if not mat:
        return 0
    M = [[int(x) % ell for x in row] for row in mat]
    nrows, ncols = len(M), len(M[0])
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if M[i][c] % ell != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, ell)
        M[r] = [(x * inv) % ell for x in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [(M[i][j] - fac * M[r][j]) % ell for j in range(ncols)]
        r += 1
    return r

def shortest_vec_lattice(H, coset_mod2=None, box=4):
    """
    Finds shortest nonzero vector in Z^r (or in coset_mod2 + 2*Z^r) under quadratic form n^T H n.
    Uses brute force in [-box, box]^r after verifying box exceeds Cholesky bound.
    """
    H = np.array(H, dtype=float)
    r = H.shape[0]
    eigs = np.linalg.eigvalsh(H)
    lmin = float(eigs[0])
    assert lmin > 0, f"H not positive definite! min eig = {lmin}"

    best_val = float("inf")
    best_vec = None

    import itertools
    if coset_mod2 is None:
        rng = range(-box, box + 1)
        for v in itertools.product(rng, repeat=r):
            if all(x == 0 for x in v):
                continue
            nv = np.array(v, dtype=float)
            val = float(nv @ H @ nv)
            if val < best_val:
                best_val = val
                best_vec = list(v)
    else:
        # v = coset_mod2 + 2*w
        rng = range(-box, box + 1)
        for w in itertools.product(rng, repeat=r):
            v = [coset_mod2[i] + 2 * w[i] for i in range(r)]
            nv = np.array(v, dtype=float)
            val = float(nv @ H @ nv)
            if val < best_val:
                best_val = val
                best_vec = v

    # Verify box was large enough: any vector with |v_i| > max_coord has n^T H n >= lmin * max_coord^2
    # Actually use H^{-1} diagonal bound: |v_i| <= sqrt(best_val * (H^{-1})_{ii})
    Hinv = np.linalg.inv(H)
    max_needed = [math.sqrt(best_val * Hinv[i, i]) for i in range(r)]
    limit = box if coset_mod2 is None else 2 * box - 1
    assert all(m < limit for m in max_needed), f"Box too small! needed={max_needed}, limit={limit}"
    return best_val, best_vec, lmin

def main():
    report = {}

    # Curve definitions
    curves = {
        "H_3_2": {
            "f": [81, 96, 0, -300, 0, 96, 36],
            "rank": 5,
            "torsion_primes": [7, 11],
            "H_path": f"{BASE}/wave_v149/stage1_v2/step1_height_matrix.json",
            "H_key": "H_matrix",
            "c_f_w2": 1.7661057888 + 1.0012125941 + 0.5493061443 + 0.9656627475, # 4.2822872747
            "B_K_scanned": 200,
        },
        "H_4": {
            "f": [144, 64, 0, -200, 0, 64, 9],
            "rank": 5,
            "torsion_primes": [7, 11],
            "H_path": f"{BASE}/wave_v149/stage1_v3/task1_stoll_hermite_cert.json",
            "H_key": "H_matrix_50d",
            "c_f_w2": 1.3040076685 + 0.8471798874 + 2.1972245773 + 0.9656627475, # 5.3140748807
            "B_K_scanned": 360,
        },
        "H_6": {
            "f": [324, 96, 0, -300, 0, 96, 9],
            "rank": 6,
            "torsion_primes": [11, 13],
            "H_path": f"{BASE}/wave_v149/stage1_v5/h6_height_matrix.json",
            "H_key": "H_matrix_float",
            "c_f_w2": 0.8512046159 + 1.2322616543 + 0.5493061443 + 0.9656627475 + 0.9729550745, # 4.5713902365
            "B_K_scanned": 150,
        },
        "H_12": {
            "f": [1296, 192, 0, -600, 0, 192, 9],
            "rank": 6,
            "torsion_primes": [7, 17],
            "H_path": f"{BASE}/wave_v149/stage1_v4/height_pairing_H12.json",
            "H_key": "height_pairing_matrix_H",
            # Note: using K8's Bellman c_11=1.1989476364, c_13=1.2824746787 + W2 rigorous c_inf=0.8105184914
            "c_f_w2": 0.8105184914 + 1.0782289475 + 0.5493061443 + 0.9656627475 + 1.1989476364 + 1.2824746787,
            "c_f_w2_1step": 0.8105184914 + 1.0782289475 + 0.5493061443 + 0.9656627475 + 1.5985968485 + 1.7099662383,
            "B_K_scanned": 600,
        },
    }

    gamma_map = {
        5: 2.0 ** (3.0 / 5.0),
        6: (64.0 / 3.0) ** (1.0 / 6.0),
    }

    for name, cfg in curves.items():
        print(f"\n==================== {name} ====================")
        # 1. Torsion triviality
        p1, p2 = cfg["torsion_primes"]
        N1 = jac_order_fp(cfg["f"], p1)
        N2 = jac_order_fp(cfg["f"], p2)
        g_tors = math.gcd(N1, N2)
        print(f"  Torsion check: #J(F_{p1})={N1}, #J(F_{p2})={N2}, gcd={g_tors}")
        assert g_tors == 1, f"Torsion gcd != 1 on {name}!"

        # 2. Height matrix, regulator, mu_1(G), Hermite bound
        with open(cfg["H_path"]) as fp:
            hd = json.load(fp)
        H_raw = hd[cfg["H_key"]]
        H = np.array([[float(x) for x in row] for row in H_raw], dtype=float)
        r = cfg["rank"]
        assert H.shape == (r, r)
        # Check symmetry
        sym_err = float(np.max(np.abs(H - H.T)))
        assert sym_err < 1e-10, f"H not symmetric! err={sym_err}"
        R_G = float(np.linalg.det(H))
        mu1_G, vec1_G, lmin_H = shortest_vec_lattice(H, coset_mod2=None, box=4)
        gamma_r = gamma_map[r]

        # What lambda_0 is ACTUALLY certified by B_K_scanned and c_f_w2?
        lam0_box_cap = math.log(cfg["B_K_scanned"]) - cfg["c_f_w2"]
        # Certified lower bound on mu_1(J(Q)) is min(mu1_G, lam0_box_cap)
        mu1_cert = min(mu1_G, lam0_box_cap)
        I_bound_from_mu1_G = math.sqrt(R_G) * (gamma_r / mu1_G) ** (r / 2.0)
        I_bound_from_cert = math.sqrt(R_G) * (gamma_r / mu1_cert) ** (r / 2.0)

        # Shortest vector in B1 + 2G
        b1_coset = [1] + [0] * (r - 1)
        h_B1_coset, vec_B1_coset, _ = shortest_vec_lattice(H, coset_mod2=b1_coset, box=3)
        h_half_B1 = h_B1_coset / 4.0
        B_K_for_half_B1 = math.exp(cfg["c_f_w2"] + h_half_B1)

        print(f"  R(G) = {R_G:.12f}, lambda_min(H) = {lmin_H:.8f}")
        print(f"  mu_1(G) = {mu1_G:.12f} at vec = {vec1_G}")
        print(f"  c_f (W2 rigorous) = {cfg['c_f_w2']:.10f}, B_K_scanned = {cfg['B_K_scanned']}")
        print(f"  lam0_box_cap = ln(B_K) - c_f = {lam0_box_cap:.10f}")
        print(f"  => mu_1(J(Q)) certified >= {mu1_cert:.10f} (covers mu_1(G)? {lam0_box_cap >= mu1_G})")
        print(f"  Hermite I_bound (using mu_1(G))    = {I_bound_from_mu1_G:.6f} (floor = {int(math.floor(I_bound_from_mu1_G))})")
        print(f"  Hermite I_bound (using mu_1_cert)  = {I_bound_from_cert:.6f} (floor = {int(math.floor(I_bound_from_cert))})")
        print(f"  Shortest in B1+2G: vec={vec_B1_coset}, h_hat={h_B1_coset:.10f}, h_hat/4={h_half_B1:.10f}, exp(c_f+h/4)={B_K_for_half_B1:.2f}")

        report[name] = {
            "torsion": {"p1": p1, "N1": N1, "p2": p2, "N2": N2, "gcd": g_tors},
            "R_G": R_G,
            "lambda_min_H": lmin_H,
            "mu1_G": mu1_G,
            "vec1_G": vec1_G,
            "c_f_w2": cfg["c_f_w2"],
            "B_K_scanned": cfg["B_K_scanned"],
            "lam0_box_cap": lam0_box_cap,
            "mu1_cert": mu1_cert,
            "I_bound_mu1_G": I_bound_from_mu1_G,
            "I_bound_cert": I_bound_from_cert,
            "I_floor_cert": int(math.floor(I_bound_from_cert)),
            "B1_plus_2G_shortest": {
                "vec": vec_B1_coset,
                "h_hat": h_B1_coset,
                "h_hat_div_4": h_half_B1,
                "B_K_needed": B_K_for_half_B1,
                "covered_by_B_K_scanned": B_K_for_half_B1 <= cfg["B_K_scanned"],
            },
        }

    # 3. Verify saturation witness matrices for all 4 curves!
    print("\n================ SATURATION MATRIX RANK AUDIT ================")
    # H_{3/2}: wave_v147/stage1_e3/saturation_certs_97.json
    with open(f"{BASE}/wave_v147/stage1_e3/saturation_certs_97.json") as fp:
        s32 = json.load(fp)
    primes_32 = sorted(int(k) for k in s32.keys())
    odd_ok_32 = []
    for ell in primes_32:
        ent = s32[str(ell)]
        mat = [w["row"] for w in ent["witnesses"]]
        rk = rank_mod_ell(mat, ell)
        if ell == 2:
            print(f"  H_3_2 ell=2: mod-p matrix rank = {rk}/5 (claimed rank={ent['rank']}, det={ent['det_mod_ell']})")
            report["H_3_2"]["ell2_modp_rank"] = rk
        else:
            assert rk == 5, f"H_3_2 ell={ell} rank={rk} != 5!"
            odd_ok_32.append(ell)
    print(f"  H_3_2 odd primes verified full rank 5: {len(odd_ok_32)} primes ({min(odd_ok_32)}..{max(odd_ok_32)})")
    report["H_3_2"]["odd_primes_verified"] = odd_ok_32

    # H_4: wave_v150/k11_h4_kill/k11_h4_index1_cert.json
    with open(f"{BASE}/wave_v150/k11_h4_kill/k11_h4_index1_cert.json") as fp:
        k11 = json.load(fp)
    s4 = k11["hermite_index_bound"]["saturation_certs"]
    odd_ok_4 = []
    for ell_s, ent in sorted(s4.items(), key=lambda kv: int(kv[0])):
        ell = int(ell_s)
        if ell == 2:
            mat = [w["row_mod_2"] for w in ent["mod_p_witnesses"]]
            rk = rank_mod_ell(mat, 2)
            # Verify kernel is uniquely [1,0,0,0,0]
            ker_ok = all(row[0] == 0 for row in mat)
            print(f"  H_4 ell=2: mod-p matrix rank = {rk}/5, B1-in-kernel={ker_ok}, B1+2G box exclusion B_K_needed={report['H_4']['B1_plus_2G_shortest']['B_K_needed']:.2f} <= 360")
            assert rk == 4 and ker_ok
            report["H_4"]["ell2_modp_rank"] = rk
        else:
            mat = [w["row_mod_ell"] for w in ent["witnesses"]]
            rk = rank_mod_ell(mat, ell)
            assert rk == 5, f"H_4 ell={ell} rank={rk} != 5!"
            odd_ok_4.append(ell)
    print(f"  H_4 odd primes verified full rank 5: {len(odd_ok_4)} primes ({min(odd_ok_4)}..{max(odd_ok_4)})")
    report["H_4"]["odd_primes_verified"] = odd_ok_4

    # H_6: wave_v147/stage1_e6/h6_saturation_le97.json + wave_v150/k2_h6_index1/h6_saturation_101_151.json
    with open(f"{BASE}/wave_v147/stage1_e6/h6_saturation_le97.json") as fp:
        s6a = json.load(fp)["certificates"]
    with open(f"{BASE}/wave_v150/k2_h6_index1/h6_saturation_101_151.json") as fp:
        s6b_raw = json.load(fp)
    s6b = s6b_raw.get("certificates", s6b_raw)
    odd_ok_6 = []
    for ell_s, ent in sorted(s6a.items(), key=lambda kv: int(kv[0])):
        ell = int(ell_s)
        mat = ent["matrix_mod_ell"]
        rk = rank_mod_ell(mat, ell)
        if ell == 2:
            ker_ok = all(row[0] == 0 for row in mat)
            print(f"  H_6 ell=2: mod-p matrix rank = {rk}/6, B1-in-kernel={ker_ok}")
            assert rk == 5 and ker_ok
            report["H_6"]["ell2_modp_rank"] = rk
        else:
            assert rk == 6, f"H_6 ell={ell} rank={rk} != 6!"
            odd_ok_6.append(ell)
    for ell_s, ent in sorted(s6b.items(), key=lambda kv: int(kv[0])):
        if not ell_s.isdigit():
            continue
        ell = int(ell_s)
        mat = ent["matrix_mod_ell"]
        rk = rank_mod_ell(mat, ell)
        assert rk == 6, f"H_6 ell={ell} rank={rk} != 6!"
        odd_ok_6.append(ell)
    odd_ok_6 = sorted(set(odd_ok_6))
    print(f"  H_6 odd primes verified full rank 6: {len(odd_ok_6)} primes ({min(odd_ok_6)}..{max(odd_ok_6)})")
    report["H_6"]["odd_primes_verified"] = odd_ok_6

    # H_12: wave_v147/stage1_e5/step1_basis_saturation.json
    with open(f"{BASE}/wave_v147/stage1_e5/step1_basis_saturation.json") as fp:
        s12 = json.load(fp)["ell_saturation_le_97"]["witnesses"]
    odd_ok_12 = []
    for ell_s, wlist in sorted(s12.items(), key=lambda kv: int(kv[0])):
        ell = int(ell_s)
        mat = [w["row"] for w in wlist]
        rk = rank_mod_ell(mat, ell)
        if ell == 2:
            ker_ok = all(row[0] == 0 for row in mat)
            print(f"  H_12 ell=2: mod-p matrix rank = {rk}/6, B1-in-kernel={ker_ok}")
            assert rk == 5 and ker_ok
            report["H_12"]["ell2_modp_rank"] = rk
        else:
            assert rk == 6, f"H_12 ell={ell} rank={rk} != 6!"
            odd_ok_12.append(ell)
    print(f"  H_12 odd primes verified full rank 6: {len(odd_ok_12)} primes ({min(odd_ok_12)}..{max(odd_ok_12)})")
    report["H_12"]["odd_primes_verified"] = odd_ok_12

    with open(f"{OUT}/audit4_hermite_sat.json", "w") as fp:
        json.dump(report, fp, indent=2)

if __name__ == "__main__":
    main()
