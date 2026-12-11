#!/usr/bin/env python3
"""
Hostile Audit of Original k=5 Equation F_5(u) = R * F_5(v) over Z_2 and Z_3.
1. Verifies exact overlap factor g_5(x) = P_5(x-3) / lcm(x-2..x+2) mod 12.
2. Classifies ALL Erdős-admissible residue classes (u mod 12, v mod 12) for R in {12, 6, 4, 3/2}.
3. Exhaustively enumerates (u, v) mod 2^10 and mod 3^6 satisfying q_R F_5(u) == p_R F_5(v)
   with Erdős congruence constraints, tracking all possible v_p(t) and t mod p^m.
4. Checks the 0/0 boundary t^5 == R mod 2^k and mod 3^k.
"""
import math
import json
from fractions import Fraction
from collections import defaultdict

def F5(x):
    return x * (x*x - 1) * (x*x - 4)

def g5_exact(x):
    nums = [x - 2, x - 1, x, x + 1, x + 2]
    prod = 1
    lc = 1
    for a in nums:
        prod *= a
        lc = math.lcm(lc, a)
    assert prod % lc == 0
    return prod // lc

# 1. Verify g_5(x) depends ONLY on x mod 12
g5_mod12 = {}
for x in range(3, 500):
    g = g5_exact(x)
    r = x % 12
    if r in g5_mod12:
        assert g5_mod12[r] == g, f"Mismatch at x={x}: {g} != {g5_mod12[r]}"
    else:
        g5_mod12[r] = g

print("=== 1. Verified g_5(x) mod 12 (for all x in [3, 499]) ===")
for r in range(12):
    print(f"  x == {r:2d} (mod 12): g_5(x) = {g5_mod12[r]:2d}")

# 2. Classify all Erdős-admissible (u mod 12, v mod 12) for R in {12, 6, 4, 3/2}
Rs = [(12, 1, "12"), (6, 1, "6"), (4, 1, "4"), (3, 2, "3/2")]

def v_p(n, p):
    if n == 0:
        return 999
    v = 0
    n = abs(n)
    while n % p == 0:
        n //= p
        v += 1
    return v

results = {}

for pR, qR, name in Rs:
    R_frac = Fraction(pR, qR)
    pairs12 = []
    for u12 in range(12):
        for v12 in range(12):
            if Fraction(g5_mod12[u12], g5_mod12[v12]) == R_frac:
                pairs12.append((u12, v12))
    # Group by (g5(u), g5(v))
    cases = defaultdict(list)
    for u12, v12 in pairs12:
        cases[(g5_mod12[u12], g5_mod12[v12])].append((u12, v12))

    print(f"\n=== 2. R = {name} ({pR}/{qR}): {len(pairs12)} residue pairs mod 12 in {len(cases)} subcases ===")
    case_info = []
    for (gu, gv), plist in sorted(cases.items()):
        u_mod4 = sorted(set(u % 4 for u, _ in plist))
        v_mod4 = sorted(set(v % 4 for _, v in plist))
        u_mod3 = sorted(set(u % 3 for u, _ in plist))
        v_mod3 = sorted(set(v % 3 for _, v in plist))
        print(f"  Case (g_u={gu}, g_v={gv}): u%4 in {u_mod4}, v%4 in {v_mod4}, u%3 in {u_mod3}, v%3 in {v_mod3}")

        # Exhaustive 2-adic check mod 2^10 = 1024
        M2 = 1024
        F5_mod2 = [F5(x) % M2 for x in range(M2)]
        rhs_buckets2 = defaultdict(list)
        for v in range(M2):
            if v % 4 in v_mod4:
                rhs_buckets2[(pR * F5_mod2[v]) % M2].append(v)

        v2_t_seen = set()
        t_mod8_by_v2 = defaultdict(set)
        sol_count_2 = 0
        for u in range(M2):
            if u % 4 not in u_mod4:
                continue
            lhs = (qR * F5_mod2[u]) % M2
            for v in rhs_buckets2.get(lhs, ()):
                sol_count_2 += 1
                vu = v_p(u, 2) if u != 0 else 10
                vv = v_p(v, 2) if v != 0 else 10
                vt = vu - vv
                v2_t_seen.add(vt)
                if u != 0 and v != 0:
                    uu = (u >> vu) % 8
                    vv_odd = (v >> vv) % 8
                    t_unit = (uu * pow(vv_odd, -1, 8)) % 8
                    t_mod8_by_v2[vt].add(t_unit)

        # Exhaustive 3-adic check mod 3^6 = 729
        M3 = 729
        F5_mod3 = [F5(x) % M3 for x in range(M3)]
        rhs_buckets3 = defaultdict(list)
        for v in range(M3):
            if v % 3 in v_mod3:
                rhs_buckets3[(pR * F5_mod3[v]) % M3].append(v)

        v3_t_seen = set()
        t_mod9_by_v3 = defaultdict(set)
        sol_count_3 = 0
        for u in range(M3):
            if u % 3 not in u_mod3:
                continue
            lhs = (qR * F5_mod3[u]) % M3
            for v in rhs_buckets3.get(lhs, ()):
                sol_count_3 += 1
                vu = v_p(u, 3) if u != 0 else 6
                vv = v_p(v, 3) if v != 0 else 6
                vt = vu - vv
                v3_t_seen.add(vt)
                if u != 0 and v != 0 and vu < 5 and vv < 5:
                    uu = (u // (3**vu)) % 9
                    vv_u = (v // (3**vv)) % 9
                    t_unit = (uu * pow(vv_u, -1, 9)) % 9
                    t_mod9_by_v3[vt].add(t_unit)

        print(f"    [mod 2^10] #sols={sol_count_2}, v_2(t) in {sorted(v2_t_seen)}")
        print(f"    [mod 3^6 ] #sols={sol_count_3}, v_3(t) in {sorted(v3_t_seen)}")
        if 0 in t_mod9_by_v3:
            print(f"      at v_3(t)=0: t mod 9 in {sorted(t_mod9_by_v3[0])}")

        case_info.append({
            "g_u": gu, "g_v": gv,
            "u_mod4": u_mod4, "v_mod4": v_mod4,
            "u_mod3": u_mod3, "v_mod3": v_mod3,
            "mod2_10_sols": sol_count_2,
            "v2_t_seen": sorted(v2_t_seen),
            "mod3_6_sols": sol_count_3,
            "v3_t_seen": sorted(v3_t_seen),
            "v3_0_t_mod9": sorted(t_mod9_by_v3.get(0, set())),
        })

    # 4. Check 0/0 boundary: qR * t^5 == pR mod 2^k and mod 3^k
    # In Z_p: v_p(t^5) = 5*v_p(t) must equal v_p(R)
    v2_R = v_p(pR, 2) - v_p(qR, 2)
    v3_R = v_p(pR, 3) - v_p(qR, 3)
    t5_eq_R_Q2 = (v2_R % 5 == 0)
    t5_eq_R_Q3 = (v3_R % 5 == 0)
    print(f"  [0/0 check] t^5 = R soluble in Q_2? {t5_eq_R_Q2} (v_2(R)={v2_R}); in Q_3? {t5_eq_R_Q3} (v_3(R)={v3_R})")

    results[name] = {
        "R": name,
        "cases": case_info,
        "t5_eq_R_soluble_Q2": t5_eq_R_Q2,
        "t5_eq_R_soluble_Q3": t5_eq_R_Q3,
    }

import os
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "original_eq_padic_audit.json"), "w") as f:
    json.dump(results, f, indent=2)
print("\nSaved original_eq_padic_audit.json")
