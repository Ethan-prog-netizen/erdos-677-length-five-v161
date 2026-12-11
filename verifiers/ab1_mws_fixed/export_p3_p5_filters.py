import sys, json, math
import sympy as sp
import os
sys.path.insert(0, os.environ.get("ERDOS677_H12_DIR", os.path.dirname(os.path.abspath(__file__))))
from step2_padic_11_13_neron import JacH12Qp, Qp, F_ASC, p_monic, p_mod, p_divmod, p_sub, p_mul

class SafeJacH12Qp(JacH12Qp):
    def _reduce(self, u, v, n):
        p, prec = self.p, self.prec
        Vp = self.G_inf; Vm = [(-c) for c in Vp]; c3 = Qp(3, p, prec)
        u = p_monic(u, p, prec); v = p_mod(v, u, p, prec); du = len(u) - 1
        def chk_rem(rem):
            for x in rem:
                assert x.is_zero() or x.v >= prec // 3, f"Real remainder: v={x.v}"
        if du == 4:
            u_new, rem = p_divmod(p_sub(self.F, p_mul(v, v, p, prec), p, prec), u, p, prec)
            chk_rem(rem); u_new = p_monic(u_new, p, prec); du_new = len(u_new) - 1
            v_new = p_mod([(-x) for x in v], u_new, p, prec)
            n = (n + du - 3) if (len(v) == 4 and (v[3] - c3).v >= prec // 3) else (n + 3 - du_new)
            u, v, du = u_new, v_new, du_new
        if du == 3:
            vt = p_sub(Vp, p_mod(p_sub(Vp, v, p, prec), u, p, prec), p, prec)
            u_new, rem = p_divmod(p_sub(self.F, p_mul(vt, vt, p, prec), p, prec), u, p, prec)
            chk_rem(rem); u_new = p_monic(u_new, p, prec)
            v_new = p_mod([(-x) for x in vt], u_new, p, prec); u, v, du = u_new, v_new, len(u_new) - 1
        while n > 2 - du:
            vt = p_sub(Vp, p_mod(p_sub(Vp, v, p, prec), u, p, prec), p, prec)
            u_new, rem = p_divmod(p_sub(self.F, p_mul(vt, vt, p, prec), p, prec), u, p, prec)
            chk_rem(rem); u_new = p_monic(u_new, p, prec)
            v_new = p_mod([(-x) for x in vt], u_new, p, prec); n = n + du - 3; u, v, du = u_new, v_new, len(u_new) - 1
        while n < 0:
            vt = p_sub(Vm, p_mod(p_sub(Vm, v, p, prec), u, p, prec), p, prec)
            u_new, rem = p_divmod(p_sub(self.F, p_mul(vt, vt, p, prec), p, prec), u, p, prec)
            chk_rem(rem); u_new = p_monic(u_new, p, prec); du_new = len(u_new) - 1
            v_new = p_mod([(-x) for x in vt], u_new, p, prec); n = n + 3 - du_new; u, v, du = u_new, v_new, du_new
        return (u, v, n)

def mul_J(J, D, k):
    if k < 0: D = J.neg(D); k = -k
    res = J.zero; base = D
    while k > 0:
        if k & 1: res = J.add(res, base)
        k >>= 1
        if k: base = J.add(base, base)
    return res

def make_log_fn(J, B0, mult, min_v1):
    p, prec = J.p, J.prec
    def raw(D):
        E = mul_J(J, D, mult)
        u, v, n = E
        if len(u) == 1: return (Qp(0, p, prec), Qp(0, p, prec))
        if not (len(u) == 3 and u[0].v >= 0 and u[1].v >= 0 and len(v) == 2 and v[1].v <= min_v1):
            return None
        inv_v1 = Qp(1, p, prec) / v[1]
        return (inv_v1 / Qp(mult, p, prec), (-u[1]) * inv_v1 / Qp(2 * mult, p, prec))
    lB0 = raw(B0)
    assert lB0 is not None
    def safe(D):
        for k in [0, 1, -1, 2, -2, 3]:
            try:
                Dk = D if k == 0 else J.add(D, mul_J(J, B0, k))
                res = raw(Dk)
                if res is not None:
                    return (res[0] - Qp(k, p, prec)*lB0[0], res[1] - Qp(k, p, prec)*lB0[1])
            except Exception:
                continue
        raise RuntimeError(f"log_safe failed at p={p}")
    return safe

known_44 = json.load(open(os.path.join(os.environ.get("ERDOS677_H12_DIR", "."), "known_44_pts_coords.json")))

# ==================== 1. p = 3 UNIMODULAR LOG MOD 27 ====================
J3 = SafeJacH12Qp(3, prec=150)
B3 = [J3.inf_plus_minus_inf_minus(), J3.rational_pt(-1,1,39), J3.rational_pt(1,1,33),
      J3.rational_pt(-2,1,12), J3.rational_pt(2,1,60), J3.rational_pt(-1,2,285)]
log3 = make_log_fn(J3, B3[0], 12 * 3**8, -5)
logB3 = [log3(b) for b in B3]

def to_mod(x, p, scale, M):
    if x.is_zero(): return 0
    v = x.v + scale
    assert v >= 0, f"neg v={v}"
    if (p ** v) >= M: return 0
    return ((p ** v) * x.u) % M

# Unimodular map (L0 mod 27, (L0 - L1)/3 mod 27)
B3_uni_27 = [[to_mod(x0, 3, 0, 27), to_mod((x0 - x1) / Qp(3, 3, J3.prec), 3, 0, 27)] for x0, x1 in logB3]
B3_0_81 = (to_mod(logB3[0][0], 3, 0, 81), to_mod(logB3[0][1], 3, 0, 81))

# Verify ALL 21 affine known points for p=3
for item in known_44:
    t_str = item["t"]
    a, b = map(int, t_str.split("/")) if "/" in t_str else (int(t_str), 1)
    y_num = math.isqrt(sum(F_ASC[k] * (a**k) * (b**(6-k)) for k in range(7)))
    lP = log3(J3.rational_pt(a, b, y_num))
    p_u = [to_mod(lP[0], 3, 0, 27), to_mod((lP[0] - lP[1]) / Qp(3, 3, J3.prec), 3, 0, 27)]
    c = item["coords_plus"]
    e_u = [sum(c[j] * B3_uni_27[j][k] for j in range(6)) % 27 for k in range(2)]
    assert p_u == e_u, f"p=3 mismatch at {t_str}: {p_u} vs {e_u}"
print("p=3 unimodular log mod 27: ALL 21/21 affine known points VERIFIED!")

# Exact p=3 Erdős locus mod 27 (Disk A + Disk B)
ws = sp.Symbol('w')
Sw_inv = sp.series((1 + sp.Rational(64, 3)*ws - sp.Rational(200, 3)*ws**3 + sp.Rational(64, 3)*ws**5 + 144*ws**6)**(-sp.Rational(1, 2)), ws, 0, 10).removeO()
I0_poly = sp.integrate(-ws * Sw_inv / 6, ws)
I1_poly = sp.integrate(-Sw_inv / 6, ws)

def eval_series_mod81(poly, w_val):
    val = poly.subs(ws, w_val)
    num, den = int(val.p), int(val.q)
    vn = 0
    while num != 0 and num % 3 == 0: num //= 3; vn += 1
    vd = 0
    while den % 3 == 0: den //= 3; vd += 1
    v = vn - vd
    if v >= 4: return 0
    return ((3**v) * num * pow(den, -1, 81)) % 81

E3_uni_27 = set()
for k in range(81):
    w_val = 9 * k
    l0 = eval_series_mod81(I0_poly, w_val)
    l1 = eval_series_mod81(I1_poly, w_val)
    for a, b in [(l0, l1), ((-B3_0_81[0] - l0) % 81, (-B3_0_81[1] - l1) % 81)]:
        if (a - b) % 3 == 0:
            E3_uni_27.add((a % 27, ((a - b) % 81) // 3))

for mv in range(27):
    w_int = -3 + 27 * mv
    a, b = -1, -w_int
    F_num = sum(F_ASC[k] * (a**k) * (b**(6-k)) for k in range(7))
    F_qp = Qp(F_num, 3, J3.prec)
    if F_qp.v % 2 != 0 or (F_qp.u % 3) != 1: continue
    y_qp = F_qp.sqrt()
    t_qp = Qp(a, 3, J3.prec) / Qp(b, 3, J3.prec)
    b3_qp = Qp(b**3, 3, J3.prec)
    for yv in [y_qp / b3_qp, (-y_qp) / b3_qp]:
        lP = log3(J3.pt_minus_inf_plus(t_qp, yv))
        la, lb = to_mod(lP[0], 3, 0, 81), to_mod(lP[1], 3, 0, 81)
        if (la - lb) % 3 == 0:
            E3_uni_27.add((la % 27, ((la - lb) % 81) // 3))

# Sanity check: (-34/21, -) and (38/27, -) MUST be in E3_uni_27!
for item in known_44:
    if item["t"] in ("-34/21", "38/27"):
        c = item["coords_minus"]
        e_u = tuple(sum(c[j] * B3_uni_27[j][k] for j in range(6)) % 27 for k in range(2))
        assert e_u in E3_uni_27, f"{item['t']} not in E3_uni_27!"
print(f"p=3 E3_uni_27 size = {len(E3_uni_27)} / 729 (sanity checked (-34/21,-) & (38/27,-)!)")

# ==================== 2. p = 5 UNIMODULAR LOG MOD 25 ====================
J5 = SafeJacH12Qp(5, prec=100)
B5 = [J5.inf_plus_minus_inf_minus(), J5.rational_pt(-1,1,39), J5.rational_pt(1,1,33),
      J5.rational_pt(-2,1,12), J5.rational_pt(2,1,60), J5.rational_pt(-1,2,285)]
log5 = make_log_fn(J5, B5[0], 25 * 5**3, -3)
logB5 = [log5(b) for b in B5]
B5_uni_25 = [[to_mod(x0, 5, 1, 25), to_mod(x1, 5, 0, 25)] for x0, x1 in logB5]

# Verify ALL 21 affine known points for p=5
for item in known_44:
    t_str = item["t"]
    a, b = map(int, t_str.split("/")) if "/" in t_str else (int(t_str), 1)
    y_num = math.isqrt(sum(F_ASC[k] * (a**k) * (b**(6-k)) for k in range(7)))
    lP = log5(J5.rational_pt(a, b, y_num))
    p_u = [to_mod(lP[0], 5, 1, 25), to_mod(lP[1], 5, 0, 25)]
    c = item["coords_plus"]
    e_u = [sum(c[j] * B5_uni_25[j][k] for j in range(6)) % 25 for k in range(2)]
    assert p_u == e_u, f"p=5 mismatch at {t_str}: {p_u} vs {e_u}"
print("p=5 unimodular log mod 25: ALL 21/21 affine known points VERIFIED!")

def eval_F_qp5(t_qp):
    val = Qp(0, 5, J5.prec)
    for c in reversed(F_ASC): val = val * t_qp + Qp(c, 5, J5.prec)
    return val

def erdos_ok_5(t_qp, y_qp):
    t2 = t_qp * t_qp; t3 = t2 * t_qp; t5 = t3 * t2
    num = Qp(5, 5, J5.prec) * (t3 - Qp(12, 5, J5.prec)) + y_qp
    den = Qp(2, 5, J5.prec) * (t5 - Qp(12, 5, J5.prec))
    if den.is_zero(): return True
    x2 = num / den
    if x2.is_zero(): return True
    return x2.v >= 0 and (x2.v % 2 == 0) and (x2.u % 5) in (1, 4)

E5_uni_25 = {(0, 0), ((-B5_uni_25[0][0]) % 25, (-B5_uni_25[0][1]) % 25)}
for tv in range(125):
    if tv % 5 == 2: continue
    t_qp = Qp(tv, 5, J5.prec)
    y_qp = eval_F_qp5(t_qp).sqrt()
    for yv in [y_qp, -y_qp]:
        if not erdos_ok_5(t_qp, yv): continue
        lP = log5(J5.pt_minus_inf_plus(t_qp, yv))
        E5_uni_25.add((to_mod(lP[0], 5, 1, 25), to_mod(lP[1], 5, 0, 25)))
for sv in range(25):
    t_qp = Qp(2 + 5 * sv, 5, J5.prec)
    fv = eval_F_qp5(t_qp)
    if fv.v % 2 != 0 or (fv.u % 5) not in (1, 4): continue
    y_qp = fv.sqrt()
    for yv in [y_qp, -y_qp]:
        if not erdos_ok_5(t_qp, yv): continue
        lP = log5(J5.pt_minus_inf_plus(t_qp, yv))
        E5_uni_25.add((to_mod(lP[0], 5, 1, 25), to_mod(lP[1], 5, 0, 25)))
inv6_25, inv9_25 = pow(6, -1, 25), pow(9, -1, 25)
for wv in range(1, 25):
    w = 5 * wv
    l1_p = (-w * inv6_25 + 8 * inv9_25 * w * w) % 25
    E5_uni_25.add((0, l1_p))
    E5_uni_25.add(((-B5_uni_25[0][0]) % 25, (-B5_uni_25[0][1] - l1_p) % 25))

for item in known_44:
    if item["t"] in ("-34/21", "38/27"):
        c = item["coords_minus"]
        e_u = tuple(sum(c[j] * B5_uni_25[j][k] for j in range(6)) % 25 for k in range(2))
        assert e_u in E5_uni_25, f"{item['t']} not in E5_uni_25!"
print(f"p=5 E5_uni_25 size = {len(E5_uni_25)} / 625 (sanity checked (-34/21,-) & (38/27,-)!)")

out = {
    "p3_log_mod27": {"mod": 27, "B_vecs": B3_uni_27, "erdos_set": sorted([list(x) for x in E3_uni_27])},
    "p5_log_mod25": {"mod": 25, "B_vecs": B5_uni_25, "erdos_set": sorted([list(x) for x in E5_uni_25])},
}
json.dump(out, open("filters_p3_p5_log.json", "w"), indent=2)
print("Saved filters_p3_p5_log.json!")
