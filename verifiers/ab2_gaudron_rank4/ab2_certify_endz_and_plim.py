#!/usr/bin/env python3
"""
Mission AB2 — Unconditional Certificates A & B for ALL 7 Genus-2 Curves of Erdos #677 (k=5):
  Certificate A: End_{Qbar}(J(H_R)) = Z (via ordinary Frobenius charpolys with Gal = D_4 and distinct real quad subfields)
  Certificate B: P_lim is Z-linearly independent of J(H_R)(Q) modulo torsion (via Galois trace-free Q_0 = 5*P_lim - Tr(P_lim)
                 having disjoint reduction order sets S_{p1} cap S_{p2} = empty at two totally-split good primes p1, p2 >= 7).
"""
import json, math, subprocess
import sympy as sp

CURVES = [
    ("H_2",     2, 1, 1, [9, 32, 0, -100, 0, 32, 36]),
    ("H_{4/3}", 4, 3, 3, [81, 192, 0, -600, 0, 192, 144]),
    ("H_3",     3, 1, 1, [9, 48, 0, -150, 0, 48, 81]),
    ("H_{3/2}", 3, 2, 2, [36, 96, 0, -300, 0, 96, 81]),
    ("H_4",     4, 1, 1, [9, 64, 0, -200, 0, 64, 144]),
    ("H_6",     6, 1, 1, [9, 96, 0, -300, 0, 96, 324]),
    ("H_{12}", 12, 1, 1, [9, 192, 0, -600, 0, 192, 1296]),
]
# Note: y_lim = scale * 5 * alpha^3 * (alpha^2 - 1), where alpha^5 = num/den
# Check: for R = num/den, f_R(t) = scale^2 * (9t^6 + 16 R t^5 - 50 R t^3 + 16 R t + 9 R^2)
# At t = alpha: f_R(alpha) = scale^2 * (5 * alpha^3 * (alpha^2 - 1))^2!

# Step 1: Use PARI/GP to certify End_{Qbar}(J) = Z for all 7 curves
gp_code = r"""
{
curves = [
  ["H_2",     9*x^6 + 32*x^5 - 100*x^3 + 32*x + 36],
  ["H_{4/3}", 81*x^6 + 192*x^5 - 600*x^3 + 192*x + 144],
  ["H_3",     9*x^6 + 48*x^5 - 150*x^3 + 48*x + 81],
  ["H_{3/2}", 36*x^6 + 96*x^5 - 300*x^3 + 96*x + 81],
  ["H_4",     9*x^6 + 64*x^5 - 200*x^3 + 64*x + 144],
  ["H_6",     9*x^6 + 96*x^5 - 300*x^3 + 96*x + 324],
  ["H_{12}",  9*x^6 + 192*x^5 - 600*x^3 + 192*x + 1296]
];
for(i=1, #curves,
  name = curves[i][1];
  f = curves[i][2];
  disc_f = abs(poldisc(f));
  found = [];
  forprime(p=7, 500,
    if(disc_f % p == 0, next);
    cp = hyperellcharpoly(f * Mod(1, p));
    \\ cp = x^4 + c3*x^3 + c2*x^2 + p*c3*x + p^2, so a1 = -c3, a2 = c2
    a1 = -polcoeff(cp, 3);
    a2 = polcoeff(cp, 2);
    if(a2 % p == 0, next); \\ must be ordinary
    if(!polisirreducible(cp), next);
    gal = polgalois(cp);
    if(gal[1] != 8, next); \\ D_4 has order 8 (unique quadratic subfield is real!)
    \\ Check no root ratio is a root of unity (Howe-Zhu Prop 3: a1 != 0, a2 != 0, and a1^2 not in {0, a2-2p, 2(a2-2p), 3(a2-2p), 4(a2-2p)})
    if(a1 == 0 || a2 == 0, next);
    d0 = a2 - 2*p;
    if(a1^2 == d0 || a1^2 == 2*d0 || a1^2 == 3*d0 || a1^2 == 4*d0, next);
    Delta = a1^2 - 4*a2 + 8*p;
    sf = core(Delta);
    if(#found == 0 || found[1][5] != sf,
      found = concat(found, [[p, a1, a2, subst(cp, x, 1), sf, gal[1]]]);
      if(#found >= 2, break);
    );
  );
  print("ENDZ|", name, "|", found[1], "|", found[2]);
);
}
quit
"""
out = subprocess.check_output(["gp", "-q"], input=gp_code.encode()).decode()
print("=== CERTIFICATE A: End_{Qbar}(J(H_R)) = Z ===")
cert_A = {}
for line in out.strip().splitlines():
    if line.startswith("ENDZ|"):
        _, name, s1, s2 = line.split("|")
        print(f"  {name:7s}: p1={s1}, p2={s2}")
        cert_A[name] = {"p1": s1, "p2": s2}

# Step 2: Certificate B — Galois trace-free non-torsion proof for P_lim on ALL 7 curves!
def p_strip(a, p):
    a = [c % p for c in a]
    while len(a) > 1 and a[-1] == 0: a.pop()
    return a
def p_add(a, b, p):
    n = max(len(a), len(b))
    return p_strip([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)], p)
def p_sub(a, b, p):
    n = max(len(a), len(b))
    return p_strip([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)], p)
def p_mul(a, b, p):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): res[i+j] = (res[i+j] + x*y) % p
    return p_strip(res, p)
def p_divmod(a, b, p):
    a, b = p_strip(a[:], p), p_strip(b, p)
    db, inv_lb = len(b) - 1, pow(b[-1], p - 2, p)
    q = [0] * max(1, len(a) - db)
    while len(a) - 1 >= db and a != [0]:
        shift = len(a) - 1 - db
        coef = (a[-1] * inv_lb) % p
        q[shift] = coef
        for i in range(len(b)): a[shift + i] = (a[shift + i] - coef * b[i]) % p
        a = p_strip(a, p)
    return p_strip(q, p), a
def p_monic(a, p):
    a = p_strip(a, p)
    if a == [0]: return [0]
    inv = pow(a[-1], p - 2, p)
    return [(c * inv) % p for c in a]
def p_egcd(a, b, p):
    old_r, r = p_strip(a, p), p_strip(b, p)
    old_s, s, old_t, t = [1], [0], [0], [1]
    while r != [0]:
        q, rem = p_divmod(old_r, r, p)
        old_r, r = r, rem
        old_s, s = s, p_sub(old_s, p_mul(q, s, p), p)
        old_t, t = t, p_sub(old_t, p_mul(q, t, p), p)
    inv = pow(old_r[-1], p - 2, p)
    return [(c*inv)%p for c in old_r], [(c*inv)%p for c in old_s], [(c*inv)%p for c in old_t]

def cantor_add(D1, D2, F, p):
    u1, v1 = D1; u2, v2 = D2
    d1, e1, e2 = p_egcd(u1, u2, p)
    d, c1, c2 = p_egcd(d1, p_add(v1, v2, p), p)
    s1, s2, s3 = p_mul(c1, e1, p), p_mul(c1, e2, p), c2
    u = p_divmod(p_mul(u1, u2, p), p_mul(d, d, p), p)[0]
    num = p_add(p_add(p_mul(p_mul(s1, u1, p), v2, p), p_mul(p_mul(s2, u2, p), v1, p), p),
                p_mul(s3, p_add(p_mul(v1, v2, p), F, p), p), p)
    v = p_divmod(p_divmod(num, d, p)[0], u, p)[1]
    while len(u) - 1 > 2:
        u_new = p_monic(p_divmod(p_sub(F, p_mul(v, v, p), p), u, p)[0], p)
        v_new = p_divmod([(-c) % p for c in v], u_new, p)[1]
        u, v = u_new, v_new
    return (tuple(p_monic(u, p)), tuple(v))

def cantor_neg(D, p):
    return (D[0], tuple(p_strip([(-c) % p for c in D[1]], p)))

def cantor_mul(D, k, F, p):
    if k < 0:
        D = cantor_neg(D, p); k = -k
    res, base = ((1,), (0,)), D
    while k > 0:
        if k & 1: res = cantor_add(res, base, F, p)
        base = cantor_add(base, base, F, p)
        k >>= 1
    return res

def element_order(D, ordJ, F, p):
    assert cantor_mul(D, ordJ, F, p) == ((1,), (0,))
    m = ordJ
    for q in sp.factorint(ordJ).keys():
        while m % q == 0 and cantor_mul(D, m // q, F, p) == ((1,), (0,)):
            m //= q
    return m

print("\n=== CERTIFICATE B: P_lim NOT IN J(H_R)(Q) tensor Q (Galois Trace-Free Non-Torsion) ===")
t_sym, U_sym = sp.symbols('t U')
cert_B = {}

for name, num, den, scale, coeffs in CURVES:
    f_sym = sum(c * t_sym**(6-i) for i, c in enumerate(coeffs))
    f_der = sp.diff(f_sym, t_sym)
    disc_f = abs(int(sp.discriminant(f_sym, t_sym)))
    lc_sqrt = math.isqrt(coeffs[0])
    assert lc_sqrt * lc_sqrt == coeffs[0]

    # Find totally-split primes p >= 11 (p = 1 mod 5, R is 5th power mod p, f has a root mod p for odd-model Cantor)
    split_certs = []
    for p in range(11, 2000):
        if p % 5 != 1 or not sp.isprime(p) or disc_f % p == 0:
            continue
        R_mod = (num * pow(den, p - 2, p)) % p
        if pow(R_mod, (p - 1) // 5, p) != 1:
            continue
        # Find all 5 roots of x^5 = R_mod mod p
        alphas = [a for a in range(1, p) if pow(a, 5, p) == R_mod]
        assert len(alphas) == 5
        # Find a root r of f_sym mod p for odd-degree Cantor model
        rts = [r for r in range(p) if int(f_sym.subs(t_sym, r)) % p == 0]
        if not rts:
            continue
        r = rts[0]
        if r in alphas:
            continue
        A = int(f_der.subs(t_sym, r)) % p
        if A == 0:
            continue
        # Get exact #J(F_p) via GP hyperellcharpoly
        gp_q = f"cp=hyperellcharpoly(({str(f_sym).replace('t','x').replace('**','^')})*Mod(1,{p}));print(subst(cp,x,1));quit"
        ordJ = int(subprocess.check_output(["gp", "-q"], input=gp_q.encode()).decode().strip())
        # Build odd model F(U) = U^6 / A^2 * f(r + A/U)
        F_expr = sp.expand(f_sym.subs(t_sym, r + A/U_sym) * U_sym**6)
        invA2 = pow((A*A) % p, p - 2, p)
        F_poly = [(int(sp.Poly(F_expr, U_sym).nth(i)) * invA2) % p for i in range(6)]
        assert F_poly[5] == 1
        Yinf = (lc_sqrt * A * A) % p
        assert F_poly[0] == (Yinf * Yinf) % p
        # inf+ = (0, Yinf), inf- = (0, -Yinf); [P - inf+] = [(U,Y) - O_odd] - [(0, Yinf) - O_odd] = [(U,Y) - O_odd] + [(0, -Yinf) - O_odd]
        P_inf_minus = ((0, 1), ((-Yinf) % p,))
        P_divs = []
        for a in alphas:
            y_a = (scale * 5 * pow(a, 3, p) * (a*a - 1)) % p
            # Verify (a, y_a) lies on H_R mod p!
            assert (y_a * y_a - int(f_sym.subs(t_sym, a))) % p == 0
            U_a = (A * pow((a - r) % p, p - 2, p)) % p
            Y_a = (y_a * pow(U_a, 3, p) * pow(A, p - 2, p)) % p
            assert (Y_a * Y_a - sum(F_poly[i] * pow(U_a, i, p) for i in range(6))) % p == 0
            Pa = (((-U_a) % p, 1), (Y_a,))
            Da = cantor_add(Pa, P_inf_minus, F_poly, p) # [P_a - inf+]
            P_divs.append(Da)
        # Compute Tr = sum_{j=1}^5 P_divs[j]
        Tr = ((1,), (0,))
        for Da in P_divs:
            Tr = cantor_add(Tr, Da, F_poly, p)
        neg_Tr = cantor_neg(Tr, p)
        # For each i = 0..4, compute exact order of Q_0^{(i)} = 5*P_i - Tr in J(F_p)
        ords_i = []
        for Da in P_divs:
            Q0 = cantor_add(cantor_mul(Da, 5, F_poly, p), neg_Tr, F_poly, p)
            ords_i.append(element_order(Q0, ordJ, F_poly, p))
        S_p = sorted(set(ords_i))
        split_certs.append({"p": p, "ordJ": ordJ, "alphas": alphas, "orders": ords_i, "S_p": S_p})
        # Check if we have two primes with disjoint S_p!
        if len(split_certs) >= 2:
            s0 = set(split_certs[0]["S_p"])
            s1 = set(split_certs[-1]["S_p"])
            if s0.isdisjoint(s1):
                print(f"  {name:7s}: p1={split_certs[0]['p']} (#J={split_certs[0]['ordJ']}, S_p1={split_certs[0]['S_p']}), "
                      f"p2={split_certs[-1]['p']} (#J={split_certs[-1]['ordJ']}, S_p2={split_certs[-1]['S_p']}) => S_p1 cap S_p2 = EMPTY [CERTIFIED!]")
                cert_B[name] = {"p1": split_certs[0], "p2": split_certs[-1], "disjoint": True}
                break
    assert name in cert_B, f"Failed to certify {name}!"

with open("ab2_endz_and_plim_certs.json", "w") as f:
    json.dump({"cert_A_EndZ": cert_A, "cert_B_Plim_indep": cert_B}, f, indent=2)
print("\nALL 7 CURVES CERTIFIED FOR BOTH End_{Qbar}(J) = Z AND P_lim NOT IN J(Q) tensor Q!")
