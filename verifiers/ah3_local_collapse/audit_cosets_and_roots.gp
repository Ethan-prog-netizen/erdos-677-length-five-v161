/* Hostile PARI/GP Audit Part 2:
   1. Exact 3-adic root neighborhood check for all 4 curves (especially theta_inf on H_12, H_6, H_{3/2}
      and all v_3=0 roots on H_4 for Case 4A and Case 4B).
   2. Exact coset reduction audit on J(H_R)(Q)/2J(H_R)(Q) under:
      - Archimedean (t > 1)
      - 3-adic Erdos collapse
      - 2-adic Erdos collapse
      - Combined (Archimedean + 2-adic + 3-adic)
      for R in {12, 6, 4, 3/2}. */

is_qp_sq(q, p) = {
  my(v = valuation(q, p), u);
  if(q == 0, return(0));
  if(v % 2 != 0, return(0));
  u = q / p^v;
  if(p == 2,
    return((numerator(u) * Mod(denominator(u), 8)^(-1)) == Mod(1, 8));
  ,
    return(kronecker(numerator(u) * denominator(u), p) == 1);
  );
};

vec_p2(K, pr2, bid2, pi2, x) = {
  my(v = nfeltval(K, x, pr2), u, lg, res);
  u = nfeltmul(K, x, nfeltpow(K, pi2, -v));
  lg = ideallog(K, u, bid2);
  res = vector(#lg + 1, i, if(i == 1, Mod(v % 2, 2), Mod(lg[i-1] % 2, 2)));
  return(res~);
};

vec_p3(K, prs3, bids3, pis3, x) = {
  my(res = [], v, u, lg);
  for(i = 1, #prs3,
    v = nfeltval(K, x, prs3[i]);
    u = nfeltmul(K, x, nfeltpow(K, pis3[i], -v));
    lg = ideallog(K, u, bids3[i]);
    res = concat(res, [Mod(v % 2, 2)]);
    for(j = 1, #lg, res = concat(res, [Mod(lg[j] % 2, 2)]));
  );
  return(res~);
};

quotient_proj(Qbasis, dim) = {
  my(M, Kmat);
  M = matrix(dim, #Qbasis, i, j, Qbasis[j][i]);
  Kmat = matker(M~)~;
  return(Kmat);
};

add_unique(L, v) = {
  for(i = 1, #L, if(L[i] == v, return(L)));
  return(concat(L, [v]));
};

find_rat_pts(f, B) = {
  my(pts = ["inf"], a, b, val);
  if(issquare(subst(f, x, 0)), pts = concat(pts, [0]));
  for(b = 1, B,
    for(a = -B, B,
      if(a == 0 || gcd(abs(a), b) != 1, next);
      val = subst(f, x, a/b);
      if(val >= 0 && issquare(val), pts = concat(pts, [a/b]));
    );
  );
  return(pts);
};

/* Compute exact real sign invariant in (R_times/sq)^r1 / R_times */
vec_real(rroots, t) = {
  my(n = #rroots, s, res);
  if(n <= 1, return([]~));
  if(t == "inf", return(vector(n - 1, i, Mod(0, 2))~));
  s = vector(n, i, if(t - rroots[i] < 0, Mod(1, 2), Mod(0, 2)));
  res = vector(n - 1, i, s[i] + s[n]);
  return(res~);
};

split_prime_homs(f_int, pts, nprimes) = {
  my(H = [], p = 17, rts, ok, r0, r1, vec, tm, val);
  while(#H < nprimes && p < 2000,
    p = nextprime(p + 1);
    if(pollead(f_int) % p == 0, next);
    rts = lift(polrootsmod(f_int, p));
    if(#rts < 2, next);
    ok = 1;
    for(i = 1, #pts,
      if(pts[i] == "inf", next);
      if(denominator(pts[i]) % p == 0, ok = 0; break);
      tm = (numerator(pts[i]) * Mod(denominator(pts[i]), p)^(-1));
      if(subst(f_int, x, tm) == 0, ok = 0; break);
    );
    if(!ok, next);
    r0 = rts[1];
    for(k = 2, #rts,
      r1 = rts[k];
      vec = vector(#pts, i,
        if(pts[i] == "inf", Mod(0, 2),
          tm = numerator(pts[i]) * Mod(denominator(pts[i]), p)^(-1);
          val = lift((tm - r0) / (tm - r1));
          if(kronecker(val, p) == 1, Mod(0, 2), Mod(1, 2))
        )
      );
      H = concat(H, [vec]);
    );
  );
  return(H);
};

{
Rs = [12, 6, 4, 3/2];
for(idx = 1, #Rs,
  R = Rs[idx];
  f = 9*x^6 + 16*R*x^5 - 50*R*x^3 + 16*R*x + 9*R^2;
  f_int = f * denominator(content(f));
  f_int = f_int / content(f_int);
  c6 = pollead(f_int);
  g_monic = subst(f_int, x, y / c6) * c6^5;
  K = nfinit(g_monic);
  th = Mod(y, g_monic) / c6;

  print("====================================================================");
  printf("HOSTILE AUDIT PART 2: H_%s\n", R);

  /* p=2 setup */
  pr2 = idealprimedec(K, 2)[1];
  pi2 = pr2[2];
  bid2 = idealstar(K, idealpow(K, pr2, 13), 2);
  dim2 = #bid2.cyc + 1;
  P2 = quotient_proj(apply(q -> vec_p2(K, pr2, bid2, pi2, q), [-1, 2, 5]), dim2);
  d2_zero = vector(matsize(P2)[1], i, Mod(0,2))~;
  d2_2 = P2 * vec_p2(K, pr2, bid2, pi2, 2 - th);

  /* p=3 setup */
  prs3 = idealprimedec(K, 3);
  bids3 = vector(#prs3, i, idealstar(K, prs3[i], 2));
  pis3 = vector(#prs3, i, prs3[i][2]);
  dim3 = #vec_p3(K, prs3, bids3, pis3, 1);
  P3 = quotient_proj(apply(q -> vec_p3(K, prs3, bids3, pis3, q), [-1, 3]), dim3);
  d3_zero = vector(matsize(P3)[1], i, Mod(0,2))~;

  /* Real roots */
  rroots = polrootsreal(f_int);
  printf("[Real] #real roots = %d: %s\n", #rroots, vector(#rroots, i, precision(rroots[i], 9)));

  /* 1. Exact 3-adic root neighborhood check */
  fac3 = factorpadic(f_int, 3, 12);
  printf("[p=3 roots] factorpadic degrees: %s\n", vector(#fac3[,1], i, poldegree(fac3[i,1])));
  for(i = 1, #fac3[,1],
    fac_i = fac3[i, 1];
    if(poldegree(fac_i) == 1,
      rt = -polcoeff(fac_i, 0) / polcoeff(fac_i, 1);
      vr = valuation(rt, 3);
      printf("  Linear Q_3-root #%d: v_3 = %d, mod 3^4 = %s\n",
        i, vr, truncate(rt + O(3^4)));
      if(vr == -1 || vr == 0,
        cls_near = [];
        for(k = 0, 6,
          for(w = 1, 2,
            t_test = truncate(rt) + 3^k * w;
            ft = subst(f, x, t_test);
            if(ft != 0 && is_qp_sq(ft, 3),
              d3 = lift((P3 * vec_p3(K, prs3, bids3, pis3, t_test - th))~);
              cls_near = add_unique(cls_near, d3);
            );
          );
        );
        printf("    Near-root H_R(Q_3) delta3 classes (k=0..6): #=%d, ==0 only? %d, cls=%s\n",
          #cls_near, #cls_near==1 && cls_near[1]==lift(d3_zero~), cls_near);
      );
    );
  );

  /* For H_4, check ALL v_3(t)=0 residues mod 81 (Case 4A) and t==4 mod 9 (Case 4B) */
  if(R == 4,
    cls_4A = [];
    cls_4B = [];
    for(u3 = 1, 80,
      if(u3 % 3 == 0, next);
      ft = subst(f, x, u3);
      if(ft != 0 && is_qp_sq(ft, 3),
        d3 = lift((P3 * vec_p3(K, prs3, bids3, pis3, u3 - th))~);
        cls_4A = add_unique(cls_4A, d3);
        if(u3 % 9 == 4, cls_4B = add_unique(cls_4B, d3));
      );
    );
    printf("[H_4 p=3 Case 4A] mod 81 H_4(Q_3) classes: #=%d\n", #cls_4A);
    printf("[H_4 p=3 Case 4B] t==4 mod 9 (mod 81) H_4(Q_3) classes: #=%d, cls=%s\n", #cls_4B, cls_4B);
    /* Check t == 4^(1/5) in Q_3 (0/0 limit) */
    t5root = truncate(polrootspadic(x^5 - 4, 3, 10)[1]);
    d3_t5 = lift((P3 * vec_p3(K, prs3, bids3, pis3, t5root - th))~);
    printf("[H_4 p=3 0/0 limit] 4^(1/5) mod 9 = %d, on_H4=%d, in cls_4A? %d\n",
      t5root % 9, is_qp_sq(subst(f, x, t5root), 3),
      #add_unique(cls_4A, d3_t5) == #cls_4A);
  );

  /* 2. Find known rational points and extract F_2-basis of known J(Q)/2J(Q) image */
  pts = find_rat_pts(f, 50);
  printf("[Rat pts] Found %d small rational t-coords (|a|,b <= 50)\n", #pts);

  H = split_prime_homs(f_int, pts, 60);
  M_pts = matrix(#H, #pts, i, j, H[i][j]);
  rk = matrank(M_pts);
  printf("[MW image] F_2-rank of known rational points in J(Q)/2J(Q) = %d (total cosets = %d)\n", rk, 2^rk);

  basis_idx = [];
  cur_mat = matrix(#H, 0);
  for(j = 1, #pts,
    cand = matconcat([cur_mat, M_pts[, j]]);
    if(matrank(cand) > matrank(cur_mat),
      cur_mat = cand;
      basis_idx = concat(basis_idx, [j]);
    );
  );
  basis_t = vector(#basis_idx, i, pts[basis_idx[i]]);
  printf("[MW basis] Selected %d basis t-coords: %s\n", #basis_t, basis_t);

  b_real = vector(#basis_t, i, vec_real(rroots, basis_t[i]));
  b_d2   = vector(#basis_t, i, if(basis_t[i]=="inf", d2_zero, P2 * vec_p2(K, pr2, bid2, pi2, basis_t[i] - th)));
  b_d3   = vector(#basis_t, i, if(basis_t[i]=="inf", d3_zero, P3 * vec_p3(K, prs3, bids3, pis3, basis_t[i] - th)));

  tgt_real = if(#rroots <= 1, []~, vector(#rroots - 1, i, Mod(0, 2))~);
  tgt_d2 = if(R == 12 || R == 4, d2_2, d2_zero);

  tot = 2^rk;
  cnt_real = 0; cnt_p2 = 0; cnt_p3 = 0; cnt_p23 = 0; cnt_all = 0; cnt_4B_all = 0;
  surv_all = [];
  surv_4B = [];
  for(mask = 0, tot - 1,
    vr = tgt_real * 0;
    v2 = d2_zero;
    v3 = d3_zero;
    for(j = 1, rk,
      if(bittest(mask, j - 1),
        vr = vr + b_real[j];
        v2 = v2 + b_d2[j];
        v3 = v3 + b_d3[j];
      );
    );
    ok_r = (vr == tgt_real);
    ok_2 = (v2 == tgt_d2);
    if(R != 4,
      ok_3 = (v3 == d3_zero);
      ok_3_4B = 0;
    ,
      v3l = lift(v3~);
      ok_3 = (#add_unique(cls_4A, v3l) == #cls_4A);
      ok_3_4B = (#add_unique(cls_4B, v3l) == #cls_4B);
    );
    if(ok_r, cnt_real++);
    if(ok_2, cnt_p2++);
    if(ok_3, cnt_p3++);
    if(ok_2 && ok_3, cnt_p23++);
    if(ok_r && ok_2 && ok_3,
      cnt_all++;
      surv_all = concat(surv_all, [mask]);
    );
    if(R == 4 && ok_r && ok_2 && ok_3_4B,
      cnt_4B_all++;
      surv_4B = concat(surv_4B, [mask]);
    );
  );
  printf("[COSET AUDIT H_%s] Total=%d | real:%d | p=2:%d | p=3:%d | p=2&3:%d | real+p=2+p=3:%d",
    R, tot, cnt_real, cnt_p2, cnt_p3, cnt_p23, cnt_all);
  if(R == 4, printf(" | Case 4B (real+p=2+p=3):%d", cnt_4B_all));
  printf("\n");

  Bmat = matrix(#H, rk, i, j, M_pts[i, basis_idx[j]]);
  for(s = 1, #surv_all,
    m = surv_all[s];
    bits_str = concat(vector(rk, j, Str(bittest(m, j-1))));
    matched = [];
    for(p_i = 1, #pts,
      sol = matsolve(Bmat, M_pts[, p_i]);
      pm = sum(j = 1, rk, lift(sol[j]) * 2^(j-1));
      if(pm == m, matched = concat(matched, [pts[p_i]]));
    );
    is4B = if(R == 4 && #add_unique(surv_4B, m) == #surv_4B, " [CASE 4B]", "");
    printf("  Surviving coset mask=%s%s: known pts = %s\n", bits_str, is4B, matched);
  );
);
}
quit;
