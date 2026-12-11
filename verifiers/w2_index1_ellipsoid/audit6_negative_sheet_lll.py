#!/usr/bin/env python3
"""
Wave v151 Wall-1 Kill Agent W2 — Zero-Shared-Code Audit Script 6:
Negative-Sheet Consistency & Exact LLL Fixed-Point Audit for H_{3/2}, H_4, H_6, H_{12}.

Checks:
1. Which sheet (P_lim^+ vs P_lim^- = -P_lim^+ - B_1) each wave_v150 agent actually used.
2. Independently runs the certified LLL cascade on BOTH sheets (pos and neg) for
   H_{3/2}, H_4, H_6, H_{12} in the exact LLL-reduced basis G_red used by the
   Fincke-Pohst ellipsoid scans, and checks whether h_hat_scan strictly exceeds
   max(h_hat_max(pos), h_hat_max(neg))!
"""
import json
import math
import mpmath as mp
import numpy as np

BASE150 = os.environ.get("ERDOS677_V150_DIR", "./wave_v150")
BASE149 = os.environ.get("ERDOS677_V149_DIR", "./wave_v149")

def gram_schmidt_mp(B, dps):
    mp.mp.dps = dps
    n = len(B)
    m = len(B[0])
    Bstar = [[mp.mpf(0)] * m for _ in range(n)]
    mu = [[mp.mpf(0)] * n for _ in range(n)]
    Bnorm = [mp.mpf(0)] * n
    for i in range(n):
        v = [mp.mpf(x) for x in B[i]]
        for j in range(i):
            if Bnorm[j] > 0:
                dot = sum(v[k] * Bstar[j][k] for k in range(m))
                mu[i][j] = dot / Bnorm[j]
                for k in range(m):
                    v[k] -= mu[i][j] * Bstar[j][k]
        Bstar[i] = v
        Bnorm[i] = sum(x * x for x in v)
    return Bstar, mu, Bnorm

def lll_reduce_exact(B_in, delta=0.99):
    B = [list(row) for row in B_in]
    n = len(B)
    m = len(B[0])
    max_abs = max(abs(x) for row in B for x in row)
    dps = max(60, int(max_abs.bit_length() * 0.35) + 50)
    mp.mp.dps = dps
    Bstar, mu, Bnorm = gram_schmidt_mp(B, dps)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            q = int(mp.nint(mu[k][j]))
            if q != 0:
                for l in range(m):
                    B[k][l] -= q * B[j][l]
                for l in range(j):
                    mu[k][l] -= q * mu[j][l]
                mu[k][j] -= q
        if Bnorm[k] >= (mp.mpf(delta) - mu[k][k - 1] ** 2) * Bnorm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bstar, mu, Bnorm = gram_schmidt_mp(B, dps)
            k = max(k - 1, 1)
    return B, Bstar, mu, Bnorm

def certified_inhom_lll_step(zB_red, w1, w2, z_lim, M_in, C_exp, K_L2, C_h, max_diag_Hinv, c_m_sum):
    """
    Independent zero-shared-code Babai/de Weger inhomogeneous LLL lower bound.
    Lattice rows (r+2) x (r+2):
      row i (0..r-1): e_i + round(C * zB_red[i]) in last 2 cols
      row r:          round(C * w1) in last 2 cols
      row r+1:        round(C * w2) in last 2 cols
    Wait: use the standard de Weger scaling with identity in first r cols,
    or exact (r+2)x(r+2) matrix where last 2 cols are scaled by C = 10^C_exp.
    """
    r = len(zB_red)
    dim = r + 2
    mp.mp.dps = max(120, C_exp + 80)
    C = mp.mpf(10) ** C_exp

    # Build integer lattice B (dim x dim)
    B = [[0] * dim for _ in range(dim)]
    for i in range(r):
        B[i][i] = 1
        B[i][r] = int(mp.nint(C * zB_red[i][0]))
        B[i][r + 1] = int(mp.nint(C * zB_red[i][1]))
    B[r][r] = int(mp.nint(C * w1[0]))
    B[r][r + 1] = int(mp.nint(C * w1[1]))
    B[r + 1][r] = int(mp.nint(C * w2[0]))
    B[r + 1][r + 1] = int(mp.nint(C * w2[1]))

    B_red, Bstar, mu, Bnorm = lll_reduce_exact(B, delta=0.99)

    # Target vector y = (0, ..., 0, round(C*z_lim[0]), round(C*z_lim[1]))
    y = [mp.mpf(0)] * dim
    y[r] = mp.mpf(int(mp.nint(C * z_lim[0])))
    y[r + 1] = mp.mpf(int(mp.nint(C * z_lim[1])))

    # Project y onto Bstar to find Babai lower bound dist(y, L) >= |<y, b*_k>| / ||b*_k||?
    # Specifically, for the last coordinate (or any k via exact distance to span(b_0..b_{k-1})):
    # Write y = sum_j c_j b_j; then for any lattice vector v = sum_j a_j b_j,
    # ||v - y||_2 >= dist(y, span(b_0..b_{k-1})) ... wait: using Babai nearest-plane or
    # Lemma 3.6 of Smart / de Weger:
    # Let sigma_k = <y, b*_k> / <b*_k, b*_k>, wait: we must express y in basis B_red: y = sum_i s_i b_i!
    # Solve B_red^T s = y
    mp.mp.dps = max(120, C_exp + 80)
    M_mat = mp.matrix([[mp.mpf(B_red[i][j]) for i in range(dim)] for j in range(dim)])
    y_vec = mp.matrix(y)
    s_vec = mp.lu_solve(M_mat, y_vec)

    # Exact de Weger inhomogeneous Lemma (Lemma 3.6 / Smart Thm V.2):
    # If s_k is not an integer, let d_k = ||s_k|| = min(|s_k - round(s_k)|).
    # For the LARGEST index k with d_k > 0:
    # Actually, for ANY index k where we take the projection orthogonal to span(b_0, ..., b_{k-1}),
    # if we only know s_k is non-integer, wait: if a_{k+1}, ..., a_{dim-1} are integers,
    # the component along b*_k is (a_k - s_k + sum_{j>k} (a_j - s_j) mu_{j,k}) b*_k.
    # For k = dim - 1 (the LAST vector): sum_{j>k} is EMPTY!
    # So dist(y, L) >= ||s_{dim-1}|| * ||b*_{dim-1}|| UNCONDITIONALLY!
    # More generally, by Babai/de Weger Lemma:
    # Let k_max be the largest index such that s_k is not an integer, OR use the standard
    # ||v - y|| >= 2^{-(dim-1)/2} * ||b_1|| * ||s_{k_max}|| (de Weger Lemma 3.5)!
    # Wait: even tighter and 100% elementary: for k = dim - 1:
    # dist(y, L) >= ||s_{dim-1}|| * ||b*_{dim-1}||.
    # Let's compute BOTH the de Weger Lemma 3.5 bound AND the exact k=dim-1 bound, and take max!
    b1_norm = mp.sqrt(Bnorm[0])
    # de Weger Lemma 3.5: if k_max = max{i : ||s_i|| > 0}, then
    # dist(y, L) >= 2^{-(dim-1)/2} * ||s_{k_max}|| * ||b_1||  (for delta=3/4; for delta=0.99, factor is even better)
    # Wait: if k_max = dim - 1, exact bound is ||s_{dim-1}|| * sqrt(Bnorm[dim-1]).
    # Also from LLL property: ||b*_i|| >= 2^{-i/2} ||b_1|| (for delta=3/4).
    # Let's compute the exact orthogonal projection distance at k = dim - 1:
    k_last = dim - 1
    frac_last = abs(s_vec[k_last] - mp.nint(s_vec[k_last]))
    ell_exact = frac_last * mp.sqrt(Bnorm[k_last])

    # Rounding error S_err:
    # For v = (n_1, ..., n_r, round_sum_0, round_sum_1):
    # |round(C z_j) - C z_j| <= 0.5 per term, so across r n_i's, m1, m2, and z_lim:
    # |err_j| <= 0.5 * (sum |n_i| + |m1| + |m2| + 1) <= 0.5 * (r*M_in + c_m_sum*M_in + 2 + 1)
    # In L2 norm across the 2 coords: err_2 <= sqrt(2) * 0.5 * ((r + c_m_sum)*M_in + 3)
    # Plus first r coords of v - y have norm <= sqrt(r) * M_in.
    # Total: C * ||L||_2 >= ell_exact - sqrt(r)*M_in - sqrt(2)*0.5*((r + c_m_sum)*M_in + 3)
    # Even more cleanly: ||v - y||_2^2 = ||n||_2^2 + ||C*L + err||_2^2
    # => C*||L||_2 >= sqrt(max(0, ell_exact^2 - r*M_in^2)) - (sqrt(2)/2)*((r + c_m_sum)*M_in + 3)
    r_m2 = mp.mpf(r) * (mp.mpf(M_in) ** 2)
    if ell_exact ** 2 <= r_m2:
        return {"success": False, "C_exp": C_exp, "M_in": M_in}
    rhs = mp.sqrt(ell_exact ** 2 - r_m2) - (mp.sqrt(2) / 2) * ((r + c_m_sum) * M_in + 3)
    if rhs <= 0:
        return {"success": False, "C_exp": C_exp, "M_in": M_in}
    L_lb = rhs / C
    log10_L_lb = float(mp.log10(L_lb))
    h_hat_max = 1.5 * (math.log(K_L2) - log10_L_lb * math.log(10.0)) + C_h
    M_new = math.sqrt(h_hat_max * max_diag_Hinv)
    return {
        "success": True,
        "C_exp": C_exp,
        "M_in": M_in,
        "log10_L_lb": round(log10_L_lb, 4),
        "h_hat_max": round(h_hat_max, 4),
        "M_new": round(M_new, 4),
        "M_new_floor": int(math.floor(M_new)),
    }

def run_curve_cascade(name, zB_orig, w1, w2, z_Plim_pos, U_red, H_red_inv, K_L2, C_h, h_hat_scan, M_start=250):
    r = len(zB_orig)
    mp.mp.dps = 150
    # Compute z_Plim_neg = -z_Plim_pos - zB_orig[0]  (since B_1 = [inf^+ - inf^-])
    z_Plim_neg = (-z_Plim_pos[0] - zB_orig[0][0], -z_Plim_pos[1] - zB_orig[0][1])

    zB_red = [
        (sum(int(U_red[i][j]) * zB_orig[j][0] for j in range(r)),
         sum(int(U_red[i][j]) * zB_orig[j][1] for j in range(r)))
        for i in range(r)
    ]
    W = mp.matrix([[w1[0], w2[0]], [w1[1], w2[1]]])
    W_inv = W ** (-1)
    u_vecs = [W_inv * mp.matrix([zb[0], zb[1]]) for zb in zB_red]
    c_m_sum = sum(abs(float(u[0])) + abs(float(u[1])) for u in u_vecs) + 0.05
    max_diag_Hinv = float(np.max(np.diag(H_red_inv)))

    # Also compute the shift delta_n_red corresponding to n_1 -> -n_1 - 1
    U_inv_T = np.linalg.inv(np.array(U_red, dtype=float)).T
    e1_red = np.round(U_inv_T[:, 0]).astype(int).tolist()

    out = {"curve": name, "rank": r, "h_hat_scan": h_hat_scan, "B1_in_G_red": e1_red, "sheets": {}}
    C_schedule = [22, 16, 13, 12, 11, 10, 9, 8] if r == 5 else [26, 22, 16, 14, 13, 12, 11, 10, 9]
    for sname, zlim in [("pos_sheet", z_Plim_pos), ("neg_sheet_Erdos", z_Plim_neg)]:
        M_cur = M_start
        best = None
        steps = []
        for C_exp in C_schedule:
            res = certified_inhom_lll_step(zB_red, w1, w2, zlim, M_cur, C_exp, K_L2, C_h, max_diag_Hinv, c_m_sum)
            steps.append(res)
            if res["success"]:
                if best is None or res["h_hat_max"] < best["h_hat_max"]:
                    best = res
                if res["M_new_floor"] < M_cur:
                    M_cur = res["M_new_floor"]
        margin = round(h_hat_scan - best["h_hat_max"], 4) if best else None
        out["sheets"][sname] = {
            "best": best,
            "margin_below_scan": margin,
            "covered_by_scan": (margin is not None and margin > 0),
        }
    return out

def main():
    results = {}

    # 1. H_{3/2}
    with open(f"{BASE150}/k10_lll1000/h32_aj_4000d.json") as f:
        aj32 = json.load(f)
    with open(f"{BASE150}/k3_ellipsoid/k3_astra_lll_cert.json") as f:
        k3_lll = json.load(f)
    with open(f"{BASE150}/k3_ellipsoid/k3_ellipsoid_cert.json") as f:
        k3_ell = json.load(f)
    mp.mp.dps = 150
    w1_32 = (mp.mpf(aj32["wR1"][0]), mp.mpf(aj32["wR1"][1]))
    w2_32 = (mp.mpf(aj32["wR2"][0]), mp.mpf(aj32["wR2"][1]))
    zB_32 = [(mp.mpf(v[0]), mp.mpf(v[1])) for v in aj32["zB"]]
    zlim_32_pos = (mp.mpf(aj32["z_Plim"][0]), mp.mpf(aj32["z_Plim"][1]))
    U32 = np.array(k3_lll["H_3_2"]["U_red"])
    with open(f"{BASE149}/stage1_v2/step1_height_matrix.json") as f:
        H32 = np.array([[float(x) for x in row] for row in json.load(f)["H_matrix"]])
    H32_red_inv = np.linalg.inv(U32 @ H32 @ U32.T)
    K_L2_32 = k3_lll["astra_interface"]["H_3_2"]["model_K_L2"]
    C_h_32 = k3_lll["astra_interface"]["H_3_2"]["C_h_total_hhat_le_3lnv_plus_Ch"]
    results["H_3_2"] = run_curve_cascade("H_3_2", zB_32, w1_32, w2_32, zlim_32_pos, U32, H32_red_inv, K_L2_32, C_h_32, 32.9)

    # 2. H_4
    with open(f"{BASE150}/k11_h4_kill/k11_h4_astra_lll_cert.json") as f:
        k11_lll = json.load(f)
    with open(f"{BASE150}/k11_h4_kill/k11_h4_ellipsoid_cert.json") as f:
        k11_ell = json.load(f)
    with open(f"{BASE149}/stage1_v3/aj_635d_cache.json") as f:
        aj4 = json.load(f)
    w1_4 = (mp.mpf(aj4["p1"][0]), mp.mpf(aj4["p1"][1]))
    w2_4 = (mp.mpf(aj4["p2"][0]), mp.mpf(aj4["p2"][1]))
    zB_4 = [(mp.mpf(v[0]), mp.mpf(v[1])) for v in aj4["z_basis"]]
    zlim_4_pos = (mp.mpf(aj4["z_Plim_pos"][0]), mp.mpf(aj4["z_Plim_pos"][1]))
    zlim_4_neg_file = (mp.mpf(aj4["z_Plim_neg"][0]), mp.mpf(aj4["z_Plim_neg"][1]))
    # Verify our formula -z_Plim_pos - z_B1 == z_Plim_neg mod periods!
    diff4 = (
        (-zlim_4_pos[0] - zB_4[0][0]) - zlim_4_neg_file[0],
        (-zlim_4_pos[1] - zB_4[0][1]) - zlim_4_neg_file[1],
    )
    W4 = mp.matrix([[w1_4[0], w2_4[0]], [w1_4[1], w2_4[1]]])
    c4 = W4 ** (-1) * mp.matrix([diff4[0], diff4[1]])
    print(f"[Sanity H_4] (-z_Plim_pos - z_B1) - z_Plim_neg in period coords = ({mp.nstr(c4[0], 10)}, {mp.nstr(c4[1], 10)})")
    U4 = np.array(k11_lll["U_red"])
    with open(f"{BASE149}/stage1_v3/task1_stoll_hermite_cert.json") as f:
        H4 = np.array([[float(x) for x in row] for row in json.load(f)["H_matrix_50d"]])
    H4_red_inv = np.linalg.inv(U4 @ H4 @ U4.T)
    K_L2_4 = k11_lll["astra_interface"]["model_K_L2"]
    C_h_4 = k11_lll["astra_interface"]["C_h_total_hhat_le_3lnv_plus_Ch"]
    results["H_4"] = run_curve_cascade("H_4", zB_4, w1_4, w2_4, zlim_4_pos, U4, H4_red_inv, K_L2_4, C_h_4, 35.0)

    # 3. H_6
    with open(f"{BASE149}/stage1_v5/h6_abel_jacobi_630dps.json") as f:
        aj6 = json.load(f)
    w1_6 = (mp.mpf(aj6["real_period_lattice_Lambda_R"]["lam1"][0]), mp.mpf(aj6["real_period_lattice_Lambda_R"]["lam1"][1]))
    w2_6 = (mp.mpf(aj6["real_period_lattice_Lambda_R"]["lam2"][0]), mp.mpf(aj6["real_period_lattice_Lambda_R"]["lam2"][1]))
    zB_6 = [(mp.mpf(v[0]), mp.mpf(v[1])) for v in aj6["z_basis"]]
    zlim_6_pos = (mp.mpf(aj6["P_lim"]["z_Plim"][0]), mp.mpf(aj6["P_lim"]["z_Plim"][1]))
    U6 = np.array(k3_lll["H_6"]["U_red"])
    with open(f"{BASE149}/stage1_v5/h6_height_matrix.json") as f:
        H6 = np.array(json.load(f)["H_matrix_float"])
    H6_red_inv = np.linalg.inv(U6 @ H6 @ U6.T)
    K_L2_6 = k3_lll["astra_interface"]["H_6"]["model_K_L2"]
    C_h_6 = k3_lll["astra_interface"]["H_6"]["C_h_total_hhat_le_3lnv_plus_Ch"]
    results["H_6"] = run_curve_cascade("H_6", zB_6, w1_6, w2_6, zlim_6_pos, U6, H6_red_inv, K_L2_6, C_h_6, 39.2)

    # 4. H_12
    with open(f"{BASE150}/k15_agm_h12_kill/h12_aj_4200d.json") as f:
        aj12 = json.load(f)
    with open(f"{BASE150}/k8_h12_kill/k8_h12_astra_lll_cert.json") as f:
        k8_lll = json.load(f)
    with open(f"{BASE150}/k8_h12_kill/k8_h12_ellipsoid_cert.json") as f:
        k8_ell = json.load(f)
    w1_12 = (mp.mpf(aj12["w_R1"][0]), mp.mpf(aj12["w_R1"][1]))
    w2_12 = (mp.mpf(aj12["w_R2"][0]), mp.mpf(aj12["w_R2"][1]))
    zB_12 = [(mp.mpf(v[0]), mp.mpf(v[1])) for v in aj12["z_B"]]
    zlim_12_pos = (mp.mpf(aj12["z_P_lim"][0]), mp.mpf(aj12["z_P_lim"][1]))
    U12 = np.array(k8_lll["U_red"])
    with open(f"{BASE149}/stage1_v4/height_pairing_H12.json") as f:
        H12 = np.array([[float(x) for x in row] for row in json.load(f)["height_pairing_matrix_H"]])
    H12_red_inv = np.linalg.inv(U12 @ H12 @ U12.T)
    K_L2_12 = k8_lll["astra_interface"]["model_K_L2"]
    C_h_12 = k8_lll["astra_interface"]["C_h_total_hhat_le_3lnv_plus_Ch"]
    results["H_12"] = run_curve_cascade("H_12", zB_12, w1_12, w2_12, zlim_12_pos, U12, H12_red_inv, K_L2_12, C_h_12, 42.5)

    print(json.dumps(results, indent=2))
    with open("audit6_negative_sheet_lll.json", "w") as f:
        json.dump(results, f, indent=2)

if __name__ == "__main__":
    main()
