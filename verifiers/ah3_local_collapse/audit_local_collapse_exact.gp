/* Hostile PARI/GP Audit: Exact 2-adic and 3-adic Kummer maps delta_2(t), delta_3(t)
   for H_R: y^2 = 9*t^6 + 16*R*t^5 - 50*R*t^3 + 16*R*t + 9*R^2, R in {12, 6, 4, 3/2}.
   Uses exact idealstar/ideallog modulo pr2^13 (for p=2) and pr3^1 (for p=3). */

is_qp_sq(q, p) = {
  my(v = valuation(q, p), u);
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

{
Rs = [12, 6, 4, 3/2];
for(idx = 1, #Rs,
  R = Rs[idx];
  f = 9*x^6 + 16*R*x^5 - 50*R*x^3 + 16*R*x + 9*R^2;
  f_int = f * denominator(content(f));
  f_int = f_int / content(f_int);
  c6 = pollead(f_int);
  g_monic = subst(f_int, x, y / c6) * c6^5;
  print("====================================================================");
  printf("CURVE H_%s: f_R(x) = %s\n", R, f);
  K = nfinit(g_monic);
  th = Mod(y, g_monic) / c6;
  chk = subst(f, x, th);
  if(chk != 0, error("th is not a root of f!"));

  /* ---------- p = 2 SETUP ---------- */
  prs2 = idealprimedec(K, 2);
  if(#prs2 != 1 || prs2[1].e != 6 || prs2[1].f != 1, error("Unexpected p=2 splitting!"));
  pr2 = prs2[1];
  pi2 = pr2[2];
  if(nfeltval(K, pi2, pr2) != 1, error("pi2 not uniformizer!"));
  v_th_2 = nfeltval(K, th, pr2);
  printf("[p=2] e=%d, f=%d, v_{pr2}(theta) = %d (v_2(theta) = %s)\n", pr2.e, pr2.f, v_th_2, v_th_2/6);

  bid2 = idealstar(K, idealpow(K, pr2, 13), 2);
  dim2 = #bid2.cyc + 1;
  q2_gens = [-1, 2, 5];
  q2_vecs = apply(q -> vec_p2(K, pr2, bid2, pi2, q), q2_gens);
  P2 = quotient_proj(q2_vecs, dim2);
  printf("[p=2] dim(L_2^*/sq) = %d, dim(L_2^*/sq*Q_2^*) = %d\n", dim2, matsize(P2)[1]);

  d2_inf = vector(matsize(P2)[1], i, Mod(0,2))~;
  d2_0 = P2 * vec_p2(K, pr2, bid2, pi2, -th);
  d2_2 = P2 * vec_p2(K, pr2, bid2, pi2, 2 - th);
  printf("[p=2] delta2(inf) = %s\n", lift(d2_inf~));
  printf("[p=2] delta2(0)   = %s (==0? %d)\n", lift(d2_0~), d2_0 == d2_inf);
  printf("[p=2] delta2(2)   = %s (==0? %d, ==delta2(0)? %d)\n", lift(d2_2~), d2_2 == d2_inf, d2_2 == d2_0);

  printf("[p=2] Exhaustive scan over v_2(t) in [-4..4], u_2 in {1,3,5,7} (mod 8):\n");
  for(m = -4, 4,
    classes_all = [];
    classes_hr = [];
    forstep(u2 = 1, 7, 2,
      t = 2^m * u2;
      d = lift((P2 * vec_p2(K, pr2, bid2, pi2, t - th))~);
      ft = subst(f, x, t);
      on_hr = is_qp_sq(ft, 2);
      classes_all = add_unique(classes_all, d);
      if(on_hr, classes_hr = add_unique(classes_hr, d));
    );
    printf("  v_2(t) = %2d: #cls(P^1)=%d, #cls(H_R)=%d", m, #classes_all, #classes_hr);
    if(#classes_hr > 0,
      printf(" | H_R cls: %s", classes_hr);
      printf(" (==0:%d, ==d2(2):%d, ==d2(0):%d)",
        #classes_hr==1 && classes_hr[1]==lift(d2_inf~),
        #classes_hr==1 && classes_hr[1]==lift(d2_2~),
        #classes_hr==1 && classes_hr[1]==lift(d2_0~));
    );
    printf("\n");
  );

  /* ---------- p = 3 SETUP ---------- */
  prs3 = idealprimedec(K, 3);
  bids3 = vector(#prs3, i, idealstar(K, prs3[i], 2));
  pis3 = vector(#prs3, i, prs3[i][2]);
  for(i = 1, #prs3, if(nfeltval(K, pis3[i], prs3[i]) != 1, error("pi3 not uniformizer!")));
  v_th_3 = vector(#prs3, i, nfeltval(K, th, prs3[i]));
  printf("[p=3] splitting = %s, v_{pr3}(theta) = %s\n", apply(p->[p.e, p.f], prs3), v_th_3);

  dim3 = #vec_p3(K, prs3, bids3, pis3, 1);
  q3_gens = [-1, 3];
  q3_vecs = apply(q -> vec_p3(K, prs3, bids3, pis3, q), q3_gens);
  P3 = quotient_proj(q3_vecs, dim3);
  printf("[p=3] dim(L_3^*/sq) = %d, dim(L_3^*/sq*Q_3^*) = %d\n", dim3, matsize(P3)[1]);

  d3_inf = vector(matsize(P3)[1], i, Mod(0,2))~;
  printf("[p=3] Exhaustive scan over v_3(t) in [-3..3], u_3 in {1,2,4,5,7,8} (mod 9):\n");
  for(m = -3, 3,
    classes_all = [];
    classes_hr = [];
    for(u3 = 1, 8,
      if(u3 % 3 == 0, next);
      t = 3^m * u3;
      ft = subst(f, x, t);
      if(ft == 0, next);
      d = lift((P3 * vec_p3(K, prs3, bids3, pis3, t - th))~);
      on_hr = is_qp_sq(ft, 3);
      classes_all = add_unique(classes_all, d);
      if(on_hr, classes_hr = add_unique(classes_hr, d));
    );
    printf("  v_3(t) = %2d: #cls(P^1)=%d, #cls(H_R)=%d", m, #classes_all, #classes_hr);
    if(#classes_hr > 0,
      printf(" | ==0 only? %d", #classes_hr==1 && classes_hr[1]==lift(d3_inf~));
      if(#classes_hr <= 4, printf(" | cls: %s", classes_hr));
    );
    printf("\n");
  );
  if(R == 4,
    printf("[p=3] Special check for R=4 Case 4B (t == 4 mod 9, checking mod 27):\n");
    for(k = 0, 2,
      t = 4 + 9*k;
      d = lift((P3 * vec_p3(K, prs3, bids3, pis3, t - th))~);
      on_hr = is_qp_sq(subst(f, x, t), 3);
      printf("  t = %2d (mod 27): on_H4(Q_3)=%d, delta3(t) = %s (==0? %d)\n", t, on_hr, d, d == lift(d3_inf~));
    );
  );
);
}
quit;
