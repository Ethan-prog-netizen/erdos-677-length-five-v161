# Standalone Specialist Lemma: Explicit Gaudron Lower Bound and Archimedean Upper Bound ($H_2$ and $H_{4/3}$, $k = 5$)

This standalone note spells out every hypothesis, constant, and inequality of the Gaudron–Baker step used to bound $\|n\|_\infty \le M_0 = 10^{9135}$ for the rank-4 curves $H_2$ and $H_{4/3}$ in **v161** (resolving the EPAD review of `nkgh4r`). Every numerical inequality below is independently verified at 100-digit interval arithmetic (`mpmath.iv`) in `verifiers/ab2_gaudron_rank4/verify_gaudron_lemma_v161.py`.

---

## 1. Setup & Corrected Limit Point $P_{\lim}^\pm$

For $R \in \{2, 4/3\}$ with clearing scale $s_R \in \{1, 3\}$ ($s_2 = 1$, $s_{4/3} = 3$), the genus-2 curve $H_R$ is the irreducible sextic over $\mathbb{Q}$:
$$H_R:\quad y^2 = f_R(t) := s_R^2\bigl(9t^6 + 16Rt^5 - 50Rt^3 + 16Rt + 9R^2\bigr).$$
Any integer solution $(u, v)$ to $F(u) = R\,F(v)$ with $V := v + 3 \ge v_* = 30$ and $t := u/v$ satisfies
$$(t^5 - R)V^4 - 5(t^3 - R)V^2 + 4(t - R) = 0, \qquad \frac{y}{s_R} = 5(t^3 - R) - \frac{8(t - R)}{V^2}.$$
Let $K := \mathbb{Q}(\alpha)$ where $\alpha := R^{1/5}$ ($D = [K:\mathbb{Q}] = 5$). As $V \to \infty$, $(t, y) \to P_{\lim}^- \in H_R(K)$ where
$$P_{\lim}^\pm = \bigl(\alpha,\, \pm 5 s_R (\alpha^3 - R)\bigr) = \bigl(\alpha,\, \mp 5 s_R \alpha^3(\alpha^2 - 1)\bigr).$$
*(Algebraic identity verified in `verify_plim_v161.py`: $f_R(\alpha) - (5 s_R(\alpha^3 - R))^2 \equiv 0 \pmod{\alpha^5 - R}$ for all $7$ curves; this corrects the v160 typographical error $\pm 3(\alpha^3 + R)$.)*

Let $J = J(H_R)$, let $B_1, \dots, B_4 \in J(\mathbb{Q})$ be the certified Mordell–Weil basis (index $I = 1$, $J(\mathbb{Q})_{\mathrm{tors}} = \{0\}$), and let $\{\omega_{\mathbb{R},1}, \omega_{\mathbb{R},2}\}$ be a $\mathbb{Z}$-basis of the real period lattice $\operatorname{Re}(\Omega_J) = \mathbb{Z}\omega_{\mathbb{R},1} + \mathbb{Z}\omega_{\mathbb{R},2}$. For $[P - \infty^+] = \sum_{i=1}^4 n_i B_i$, the real Abel–Jacobi linear form is
$$\Lambda := \sum_{i=1}^4 n_i \mathbf{z}(B_i) + m_1 \omega_{\mathbb{R},1} + m_2 \omega_{\mathbb{R},2} - \mathbf{z}(P_{\lim}^-) \in \mathbb{R}^2 \subset \mathbb{C}^2.$$

---

## 2. Why Theorem 3.1 / Proposition A.1 (Not Theorem 1.1) Applies

The ambient algebraic group is the **pure abelian variety** $G = J^{r+3} = J^7$ of dimension $g = 2(r+3) = 14$, with algebraic point
$$p = \bigl(B_1, B_2, B_3, B_4, 0_J, 0_J, P_{\lim}^-\bigr) \in G(K),$$
logarithm $u = (\mathbf{z}(B_1), \dots, \mathbf{z}(B_4), \omega_{\mathbb{R},1}, \omega_{\mathbb{R},2}, \mathbf{z}(P_{\lim}^-)) \in t_G(\mathbb{C}) \cong \mathbb{C}^{14}$, and codimension-$t$ ($t = 2$) linear subspace $V = \ker(\Phi) \subset t_G(\mathbb{C})$, where
$$\Phi(z_1, \dots, z_7) = \sum_{i=1}^4 n_i z_i + m_1 z_5 + m_2 z_6 - z_7 \in \mathbb{C}^2.$$

1. **Why Gaudron (2006, ASENS 39(5)) Theorem 1.1 does NOT apply directly:** Theorem 1.1 requires that no nonzero multiple $mp$ lies in any *proper* algebraic subgroup $G' \subsetneq G$. Because the two period slots have $p_5 = p_6 = 0_J$, $p$ lies in $J^4 \times \{0\}^2 \times J \subsetneq G$.
2. **Why Gaudron (2006) Theorem 3.1 (eq. 14, p. 710), Appendix Proposition A.1 (eqs. 111–113, pp. 766–768), and Gaudron (2007, JNT 127) Theorem 1.2 DO apply unconditionally:** These results require only the weaker non-degeneracy hypothesis:
   $$t_{G'} + V = t_G \quad \text{for every algebraic subgroup } G' \subsetneq G \text{ containing a nonzero multiple } mp.$$
   Since $\operatorname{End}_{\overline{\mathbb{Q}}}(J) = \mathbb{Z}$ (Certificate A) and $B_1, \dots, B_4, P_{\lim}^-$ are $\mathbb{Z}$-linearly independent modulo torsion (Certificate B: $Q_0 = 5P_{\lim}^+ - \operatorname{Tr}_{K/\mathbb{Q}}(P_{\lim}^+)$ has distinct reduction orders at good primes $> 151$, hence infinite order), the Zariski closure of $\mathbb{Z}p$ is $J^4 \times \{0\}^2 \times J$. Because $\Phi$ has coefficient $-1 \neq 0$ on $z_7$, $\Phi(t_{G'}) = \mathbb{C}^2$, so $t_{G'} + V = t_G$ holds unconditionally.
3. **$\mathbb{Q}$-rational polarization on irreducible sextics:** Because $f_R$ is irreducible over $\mathbb{Q}$ (zero $\mathbb{Q}$-rational Weierstrass points), $\Theta$ is not $\mathbb{Q}$-rational. We instantiate Gaudron (2006) on the $\mathbb{Q}$-rational, ample, symmetric line bundle $L = 2\Theta = \mathcal{O}_J(2W_1 - K_{H_R})$ ($h^0(J, 2\Theta) = 4$, giving $h_F^{\mathrm{eff}} = h_F + \frac{1}{2}\log 4 = h_F + \log 2$ and $\hat{h}_{2\Theta} = \hat{h}_{\mathrm{Stoll}}$ exactly), and Gaudron (2007) on $4\Theta = (2\Theta)^{\otimes 2} \hookrightarrow \mathbb{P}^{15}_{\mathbb{Q}}$ ($\deg_{4\Theta}(J) = 32$).

---

## 3. Explicit Archimedean Upper Bound on $\|\Lambda\|_2$ and Period Bound

**Lemma (Archimedean Upper Bound).** *For any solution $(u, v)$ with $V = v + 3 \ge v_* = 30$ and $[P - \infty^+] = \sum_{i=1}^4 n_i B_i$:*
1. **Proximity to $t_{\lim}$:** Since $t_{\lim}^5 - t^5 = \frac{5(R - t^3)}{V^2} - \frac{4(R - t)}{V^4} \le \frac{5(R - t^3)}{V^2}$ and $t \ge t(30) > 1$ implies $\frac{t_{\lim}^5 - t^5}{t_{\lim} - t} \ge 5 t(30)^4$, we obtain
   $$0 < t_{\lim} - t \le \frac{C_t}{V^2}, \qquad C_t := \frac{R - t(30)^3}{t(30)^4}.$$
2. **Negative sheet pinning:** For all $V \ge 30$, $y/s_R \le 5(t_{\lim}^3 - R) + \frac{8(R - t(30))}{30^2} < 0$ ($-2.4138$ for $H_2$, $-0.7222$ for $H_{4/3}$), so $P$ lies on the negative sheet $P_{\lim}^-$.
3. **Upper bound on $\|\Lambda\|_2$:** Integrating $(1, x)^T/\sqrt{f_R(x)}$ on $[t, t_{\lim}]$ where $f_R(x) \ge f_{\min} > 0$ gives
   $$\|\Lambda\|_2 \le \frac{\sqrt{1 + t_{\lim}^2}}{\sqrt{f_{\min}}}\,(t_{\lim} - t) \le \frac{K_{L_2}}{V^2}.$$
4. **Height-to-$V$ lower bound:** Via the Cassels–Flynn Kummer coordinate $k_3$, $\hat{h}([P - \infty^+]) \le 3\ln V + C_h$ (with $C_h = c_{\mathrm{naive}} + \frac{1}{3}\ln M_\delta$). Combining with $\hat{h}([P - \infty^+]) = n^T H n \ge \lambda_{\min}(H)\|n\|_2^2 \ge \lambda_{\min}(H)\|n\|_\infty^2$ gives $\ln V \ge \frac{1}{3}(\lambda_{\min}(H)\|n\|_\infty^2 - C_h)$, hence
   $$-\ln \|\Lambda\|_2 \;\ge\; \alpha_{\mathrm{quad}}\,\|n\|_\infty^2 - C_0, \qquad \alpha_{\mathrm{quad}} := \frac{2}{3}\lambda_{\min}(H), \quad C_0 := \frac{2}{3}C_h + \ln K_{L_2}.$$
5. **Period-coefficient bound:** From $(m_1, m_2)^T = W_{\mathbb{R}}^{-1}\bigl(\Lambda + \mathbf{z}(P_{\lim}^-) - \sum_{i=1}^4 n_i \mathbf{z}(B_i)\bigr)$ and $\|\Lambda\|_2 \le K_{L_2}/30^2 < 0.001$, the height of all coefficients $M_{\mathrm{coeff}} := \max(\|n\|_\infty, |m_1|, |m_2|)$ satisfies
   $$M_{\mathrm{coeff}} \;\le\; C_{\mathrm{per}}\,\|n\|_\infty + C_{\mathrm{per},0}.$$

| Parameter | $H_2$ ($R = 2$) | $H_{4/3}$ ($R = 4/3$) |
| :--- | :---: | :---: |
| $t(30)$ | $1.1483888365$ | $1.0590957154$ |
| $C_t$ | $0.2791520657$ | $0.1155347751$ |
| $\sqrt{f_{\min}}$ (rigorous) | $2.4199457790$ | $2.1730704810$ |
| $K_{L_2}$ (safe upper) | $0.175685$ | $0.077448$ |
| $C_h$ (safe upper) | $11.305$ | $15.305$ |
| $\lambda_{\min}(H)$ | $0.0653100071$ | $0.0254664864$ |
| $\alpha_{\mathrm{quad}} = \frac{2}{3}\lambda_{\min}(H)$ | $0.0435400048$ | $0.0169776576$ |
| $C_0 = \frac{2}{3}C_h + \ln K_{L_2}$ | $\le 5.797604$ | $\le 7.645185$ |
| $C_{\mathrm{per}},\, C_{\mathrm{per},0}$ | $3.2489,\; 1.0474$ | $4.6411,\; 1.3417$ |

---

## 4. Exact Derivation of the Constant $10^{9135}$ (All Four Regimes)

With $r = 4, g_0 = 2, n = 7, g = 14, t = 2, D = 5$, we compare $-\ln\|\Lambda\|_2 \ge \alpha_{\mathrm{quad}}\|n\|_\infty^2 - C_0$ against Gaudron's lower bound $-\ln\|\Lambda\|_2 \le C_{\mathcal{G}} \cdot (\ln M_{\mathrm{coeff}})^\beta$ in all four regimes:

1. **Gaudron (2006) Proposition A.1 on $2\Theta$ ($\beta = 1$):**
   Exact eq. (111)–(113) constants: $c_{16} = \lceil 12^{14}\cdot 16!/2!\rceil$, $c_{14} = \lceil 2\cdot 18^{14}\cdot (16!/2!)^2\rceil$, $c_{13} = c_{16}\cdot 3^{14}\cdot 2^{16}\cdot 2!\cdot 14!\cdot 33^{14}\cdot 16^2$, $c_{15} = \lceil 8 c_{13}^2(48\pi+6)\cdot 16\cdot 7\rceil$, and minimal integer $c_{12} = 602{,}563{,}248$ (verified in 100-digit `mpmath.iv`: $\text{RHS}_{(112)} \le 7.9999999978 < 8 = (g+t)/2$). This gives $\log_{10} C_{A.1} \le 1215.8886$, $a = 45$ ($H_2$) / $53$ ($H_{4/3}$), and strict contradiction at:
   $$\|n\|_\infty \le 10^{622} \; (H_2), \qquad \|n\|_\infty \le 10^{623} \; (H_{4/3}).$$
2. **Gaudron (2006) Theorem 3.1 eq. (14) on $2\Theta$ ($\beta = 1$):**
   $\log_{10} c_8 = \frac{13(g+t)^2}{t}\log_{10}(10(g+t)) = 1664\log_{10}(160) \approx 3667.6557$, giving strict contradiction at:
   $$\|n\|_\infty \le 10^{1848} \; (H_2), \qquad \|n\|_\infty \le 10^{1849} \; (H_{4/3}).$$
3. **Gaudron (2007, JNT 127) Theorem 1.2 on $4\Theta \hookrightarrow \mathbb{P}^{15}_{\mathbb{Q}}$ ($\beta = 1 + g/t = 8$):**
   With $L = 4$, $\deg_{4\Theta}(J) = 32$, exact Lemme 3.7 constant
   $$c_{12} = 8^{14}\cdot 15!\cdot 16^7\cdot 32^7 = 53{,}045{,}574{,}319{,}944{,}657{,}227{,}559{,}027{,}781{,}556{,}320{,}075{,}776{,}000 \approx 5.3046 \times 10^{43},$$
   $C_0^{\mathrm{G07}} = 2 c_{12}$, and $c_5 = 40$:
   - **Rebalanced ($6g+6 = 90$, total $C_0$-exponent $153$):** strict contradiction at $\|n\|_\infty \le 10^{3402}$ (both curves).
   - **Standard ($25g = 350$, total $C_0$-exponent $413$):** strict contradiction at $\|n\|_\infty \le 10^{9127}$ (both curves).
4. **Unified Conservative Ceiling $M_0 = 10^{9135}$:**
   At $\|n\|_\infty = 10^{9135}$, 100-digit `mpmath.iv` certifies $\log_{10}(\alpha_{\mathrm{quad}}\|n\|_\infty^2 - C_0) - \log_{10}(C_{\mathcal{G}}^{\mathrm{std}}(\ln M_{\mathrm{coeff}})^8) \ge +16.2958$ ($H_2$) and $\ge +17.0077$ ($H_{4/3}$). Thus $\|n\|_\infty < 10^{9135}$ holds unconditionally under **all four** Gaudron formulations simultaneously.
