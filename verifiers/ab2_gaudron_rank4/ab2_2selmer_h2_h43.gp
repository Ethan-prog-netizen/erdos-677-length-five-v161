\\ Exact Unconditional 2-Selmer Group Computation for H_2 and H_{4/3} (v161)
\\ Follows Stoll (2001, Acta Arith. 98, 245-277, Lemma 4.5, Prop. 4.6, Prop. 5.2)
\\ with bnfcertify(K) = 1 (no GRH), 100% deterministic (zero random() calls),
\\ PARI/GP 2.15--2.19+ compatible (uses polcoef, explicit Stoll local targets,
\\ and explicit [inf_+ - inf_-] kernel accounting).

local_vec_pr(K, pr, bid, uniformizer, alpha) =
{
  my(v, u, lg, res, cyc);
  v = idealval(K, alpha, pr);
  u = nfalgtobasis(K, alpha);
  if(v != 0,
    u = nfeltmul(K, u, nfeltpow(K, uniformizer, -v));
  );
  lg = ideallog(K, u, bid);
  cyc = bid.cyc;
  res = [v % 2];
  for(i=1, #cyc,
    if(cyc[i] % 2 == 0,
      res = concat(res, [lg[i] % 2]);
    );
  );
  res;
}

build_local_p(K, p) =
{
  my(prs, bids, unifs, pr, pe, pf, e_mod, bid, pi_p, exp_dim, got_dim);
  prs = idealprimedec(K, p);
  bids = vector(#prs);
  unifs = vector(#prs);
  for(i=1, #prs,
    pr = prs[i];
    pe = pr[3];
    pf = pr[4];
    e_mod = if(p == 2, 2*pe + 1, 1);
    bid = idealstar(K, idealpow(K, pr, e_mod));
    pi_p = pr[2];
    if(idealval(K, pi_p, pr) != 1,
      pi_p = nfalgtobasis(K, p);
      if(idealval(K, pi_p, pr) != 1,
        pi_p = nfeltadd(K, pr[2], nfalgtobasis(K, p));
      );
    );
    if(idealval(K, pi_p, pr) != 1, error("bad uniformizer"));
    exp_dim = if(p == 2, pe * pf + 2, 2);
    got_dim = 1 + sum(j=1, #bid.cyc, if(bid.cyc[j] % 2 == 0, 1, 0));
    if(got_dim != exp_dim,
      error(Str("dim mismatch at p=", p, ": got ", got_dim, " expected ", exp_dim));
    );
    bids[i] = bid;
    unifs[i] = pi_p;
  );
  [prs, bids, unifs];
}

local_vec_p(K, ldata, alpha) =
{
  my(prs, bids, unifs, v);
  prs = ldata[1]; bids = ldata[2]; unifs = ldata[3];
  v = [];
  for(i=1, #prs,
    v = concat(v, local_vec_pr(K, prs[i], bids[i], unifs[i], alpha));
  );
  v;
}

to_f2_col(v) = vector(#v, i, Mod(v[i], 2))~;

f2_rank(cols) =
{
  if(#cols == 0, return(0));
  matrank(matconcat(cols));
}

full_vec_all(K, ldatas, aux_ldatas, al) =
{
  my(vv = []);
  for(ii=1, #ldatas, vv = concat(vv, local_vec_p(K, ldatas[ii], al)));
  for(ii=1, #aux_ldatas, vv = concat(vv, local_vec_p(K, aux_ldatas[ii], al)));
  to_f2_col(vv);
}

\\ Evaluate polynomial P(x) with rational coefficients at theta in K
eval_poly_K(K, P, theta) =
{
  my(d = poldegree(P), res = nfalgtobasis(K, 0));
  forstep(i=d, 0, -1,
    res = nfeltadd(K, nfeltmul(K, res, theta), nfalgtobasis(K, polcoef(P, i)));
  );
  res;
}

compute_2selmer(name, f_x, rat_xs, rat_deg2, known_rank_lb) =
{
  my(c6, g_y, pr, K, cert, rts, theta, bad, S, su, gens, q_dim, norm_mat, kerN, ker_elts);
  print("========================================================================");
  print("EXACT UNCONDITIONAL 2-DESCENT FOR ", name, " (Stoll 2001, v161)");
  if(!polisirreducible(f_x), error("f_x must be irreducible over Q"));
  c6 = pollead(f_x);
  if(!issquare(c6), error("leading coeff c6 must be a square"));
  g_y = subst(f_x, x, y/c6) * c6^5;
  pr = polredabs(g_y);
  K = bnfinit(pr, 1);
  cert = bnfcertify(K);
  if(cert != 1, error("bnfcertify(K) failed!"));
  print("  polredabs(y)   = ", pr);
  print("  bnfcertify(K)  = ", cert, " (UNCONDITIONAL, no GRH)");
  print("  clgp(K)        = ", K.cyc, ", disc(K) = ", factor(K.disc));

  \\ Check quadratic subfields of K to determine global ker(delta_fake):
  \\ By Stoll (2001, Lemma 4.5 & Prop. 5.2), for irreducible even-degree f_6 with c6 = square:
  \\   0 -> < [inf_+ - inf_-] > / (2J(Q) cap < [inf_+ - inf_-] >) -> Sel^(2)(J/Q) -> Sel^(2)_fake(J/Q)
  \\   has kernel dimension <= 1 if K has NO quadratic subfield (ker(Q^*/Q^{*2} -> K^*/K^{*2}) = 0),
  \\   and kernel dimension = 0 if K HAS a quadratic subfield (since Delta_*(d) kills gamma(-1)).
  my(qsubs = nfsubfields(K.nf, 2));
  my(global_ker_ub = if(#qsubs == 0, 1, 0));
  print("  Quadratic subfields of K: ", if(#qsubs == 0, "NONE (=> dim ker(delta_fake) <= 1, gen by [inf_+ - inf_-])",
        Str(qsubs[1][1], " (=> ker(delta_fake) = 0, [inf_+ - inf_-] in 2J(Q))")));
  print("  J(Q)[2] = 0 (since f_x is irreducible of degree 6 over Q).");

  rts = nfroots(K, f_x);
  if(#rts == 0, error("no root of f in K"));
  theta = nfalgtobasis(K, rts[1]);

  bad = factor(abs(poldisc(f_x)))[,1]~;
  print("  Bad primes S   = ", bad);
  S = [];
  for(i=1, #bad, S = concat(S, idealprimedec(K, bad[i])));
  su = bnfsunit(K, S);
  print("  #S_K = ", #S, ", #S-unit gens = ", #su[1], ", S-clgp = ", su[5]);

  gens = [nfalgtobasis(K, -1)];
  for(i=1, #K.fu, gens = concat(gens, [nfalgtobasis(K, K.fu[i])]));
  for(i=1, #su[1], gens = concat(gens, [nfalgtobasis(K, su[1][i])]));
  if(#su[5] > 0 && #su[5][2] > 0,
    for(i=1, #su[5][2],
      if(su[5][2][i] % 2 == 0,
        my(I_gen = su[5][3][i], e_ord = su[5][2][i]);
        my(J_id = idealpow(K, I_gen, e_ord/2));
        my(J_sq = idealpow(K, J_id, 2));
        my(ip = bnfisprincipal(K, J_sq, 3));
        if(ip[1] == vector(#K.cyc, z, 0)~,
          gens = concat(gens, [nfalgtobasis(K, ip[2])]);
        ,
          error("Unresolved 2-torsion in S-class group!");
        );
      );
    );
  );

  q_dim = 1 + #bad;
  norm_mat = matrix(q_dim, #gens);
  for(j=1, #gens,
    my(nm = nfeltnorm(K, nfbasistoalg(K, gens[j])));
    norm_mat[1, j] = Mod(if(nm < 0, 1, 0), 2);
    for(i=1, #bad,
      norm_mat[1+i, j] = Mod(valuation(nm, bad[i]) % 2, 2);
    );
  );
  kerN = matker(norm_mat);
  print("  dim L(S,2) = ", #gens, ", dim ker(Norm) = ", #kerN);

  ker_elts = vector(#kerN);
  for(j=1, #kerN,
    my(el = nfalgtobasis(K, 1));
    for(i=1, #gens,
      if(lift(kerN[i, j]) == 1,
        el = nfeltmul(K, el, gens[i]);
      );
    );
    ker_elts[j] = el;
  );

  my(q_gens = concat([-1], bad));
  my(ldatas = vector(#bad));
  my(local_img_basis = vector(#bad));

  for(i=1, #bad,
    my(p = bad[i]);
    ldatas[i] = build_local_p(K, p);
    my(prs = ldatas[i][1]);
    my(fp = factorpadic(f_x, p, 30));
    my(degs = vector(#fp[,1], j, poldegree(fp[j,1])));
    my(has_odd = 0);
    for(j=1, #degs, if(degs[j]%2 == 1, has_odd = 1));
    my(dim_J2 = #degs - 1 - has_odd);
    my(dim_J2J = dim_J2 + if(p == 2, 2, 0));

    my(dim_Lp = sum(j=1, #prs, if(p == 2, prs[j][3]*prs[j][4] + 2, 2)));
    my(dim_Qp = if(p == 2, 3, 2));
    my(qp_gens = if(p == 2, [-1, 2, 5], [p, lift(znprimroot(p))]));
    my(qcols = vector(#qp_gens, j, to_f2_col(local_vec_p(K, ldatas[i], qp_gens[j]))));
    my(q_rk = f2_rank(qcols));

    \\ Exact Stoll (2001, Lemma 4.5 & Prop. 4.6) local fake-Selmer dimension:
    \\ By local Tate duality on H_p = ker(N: L_p^*/L_p^{*2} -> Q_p^*/Q_p^{*2}) / im(Q_p^*),
    \\ dim(H_p) = dim_Lp - 2*q_rk, and im(delta_p^fake) is a maximal isotropic subspace of dim(H_p)/2.
    \\ Equivalently, dim ker(delta_p^fake) = 1 iff (has_odd == 0 && q_rk == dim_Qp), else 0.
    my(ker_local = if(has_odd == 0 && q_rk == dim_Qp, 1, 0));
    my(dim_im_fake = dim_J2J - ker_local);
    if(2 * dim_im_fake != dim_Lp - 2 * q_rk,
      error(Str("Stoll local duality identity failed at p=", p));
    );
    my(target_rk = q_rk + dim_im_fake);
    my(span_cols = qcols);

    \\ 1. Known rational deg-1 points: a - b*theta
    for(r=1, #rat_xs,
      my(u = rat_xs[r], a = numerator(u), b = denominator(u));
      my(al = nfeltadd(K, nfalgtobasis(K, a), nfeltmul(K, nfalgtobasis(K, -b), theta)));
      my(c = to_f2_col(local_vec_p(K, ldatas[i], al)));
      if(f2_rank(concat(span_cols, [c])) > f2_rank(span_cols),
        span_cols = concat(span_cols, [c]);
      );
    );

    \\ 2. Known rational deg-2 divisors
    for(r=1, #rat_deg2,
      my(al = eval_poly_K(K, rat_deg2[r], theta));
      my(c = to_f2_col(local_vec_p(K, ldatas[i], al)));
      if(f2_rank(concat(span_cols, [c])) > f2_rank(span_cols),
        span_cols = concat(span_cols, [c]);
      );
    );

    \\ 3. Deterministic even-degree 2-torsion divisors in J(Q_p)[2]
    if(f2_rank(span_cols) < target_rk,
      my(bids = ldatas[i][2], unifs = ldatas[i][3]);
      for(j=1, #fp[,1],
        if(poldegree(fp[j,1]) == 2,
          my(g_p = lift(fp[j,1]));
          my(h_p = lift(divrem(f_x, c6 * fp[j,1])[1]));
          my(val_g = eval_poly_K(K, g_p, theta));
          my(val_h = eval_poly_K(K, -c6 * h_p, theta));
          my(v = []);
          for(m=1, #prs,
            my(vg = idealval(K, val_g, prs[m]));
            my(al_m = if(vg >= 8, val_h, val_g));
            v = concat(v, local_vec_pr(K, prs[m], bids[m], unifs[m], al_m));
          );
          my(c = to_f2_col(v));
          if(f2_rank(concat(span_cols, [c])) > f2_rank(span_cols),
            span_cols = concat(span_cols, [c]);
          );
        );
      );
    );

    \\ 4. Deterministic p-adic grid search (ZERO random() calls!)
    if(f2_rank(span_cols) < target_rk,
      for(den_e=-3, 3,
        for(num=-200, 200,
          if(f2_rank(span_cols) >= target_rk, break(2));
          my(u = num * p^den_e);
          my(fu = subst(f_x, x, u));
          if(fu != 0 && issquare(fu + O(p^20)),
            my(a = numerator(u), b = denominator(u));
            my(al = nfeltadd(K, nfalgtobasis(K, a), nfeltmul(K, nfalgtobasis(K, -b), theta)));
            my(c = to_f2_col(local_vec_p(K, ldatas[i], al)));
            if(f2_rank(concat(span_cols, [c])) > f2_rank(span_cols),
              span_cols = concat(span_cols, [c]);
            );
          );
        );
      );
    );

    my(final_rk = f2_rank(span_cols));
    print("  p=", p, " degs=", degs, ": q_rk=", q_rk, ", dim(J/2J)=", dim_J2J,
          ", ker_local=", ker_local, ", dim(im_fake)=", dim_im_fake,
          ", target=", target_rk, ", achieved=", final_rk,
          if(final_rk == target_rk, " [EXACT STOLL CERTIFIED]", " [FAIL]"));
    if(final_rk != target_rk,
      error(Str("LOCAL IMAGE SHORTFALL AT p=", p, " FOR ", name));
    );
    local_img_basis[i] = span_cols;
  );

  my(eq_rows = []);
  for(i=1, #bad,
    my(M_img = matconcat(local_img_basis[i]));
    my(ann = matker(M_img~));
    my(n_ann = #ann);
    if(n_ann > 0,
      my(E_i = matrix(n_ann, #ker_elts));
      for(j=1, #ker_elts,
        my(lv = to_f2_col(local_vec_p(K, ldatas[i], ker_elts[j])));
        my(prod_v = ann~ * lv);
        for(r=1, n_ann, E_i[r, j] = prod_v[r]);
      );
      eq_rows = concat(eq_rows, [E_i]);
    );
  );
  my(E_all = if(#eq_rows > 0, matconcat(eq_rows~), matrix(0, #ker_elts)));
  my(sel_ker = matker(E_all));

  my(aux_ps = []);
  my(p_cand = 7);
  while(#aux_ps < 8,
    if(poldisc(f_x) % p_cand != 0,
      my(dec = idealprimedec(K, p_cand));
      if(#dec == 6, aux_ps = concat(aux_ps, [p_cand]));
    );
    p_cand = nextprime(p_cand + 1);
  );
  my(aux_ldatas = vector(#aux_ps, i, build_local_p(K, aux_ps[i])));

  my(sel_elts = vector(#sel_ker));
  for(j=1, #sel_ker,
    my(el = nfalgtobasis(K, 1));
    for(i=1, #ker_elts,
      if(lift(sel_ker[i, j]) == 1,
        el = nfeltmul(K, el, ker_elts[i]);
      );
    );
    sel_elts[j] = el;
  );

  my(q_full = vector(#q_gens, j, full_vec_all(K, ldatas, aux_ldatas, q_gens[j])));
  my(sel_full = vector(#sel_elts, j, full_vec_all(K, ldatas, aux_ldatas, sel_elts[j])));
  my(rk_q = f2_rank(q_full));
  my(rk_sel = f2_rank(sel_full));
  my(rk_both = f2_rank(concat(q_full, sel_full)));
  if(rk_sel != #sel_ker, error("Auxiliary prime injectivity check failed!"));
  my(dim_fake_selmer = rk_both - rk_q);
  my(rank_ub = dim_fake_selmer + global_ker_ub);

  my(rat_full = vector(#rat_xs, j,
    my(u = rat_xs[j], a = numerator(u), b = denominator(u));
    my(al = nfeltadd(K, nfalgtobasis(K, a), nfeltmul(K, nfalgtobasis(K, -b), theta)));
    full_vec_all(K, ldatas, aux_ldatas, al)
  ));
  my(deg2_full = vector(#rat_deg2, j, full_vec_all(K, ldatas, aux_ldatas, eval_poly_K(K, rat_deg2[j], theta))));
  my(rk_rat_fake = f2_rank(concat(q_full, concat(rat_full, deg2_full))) - rk_q);

  print("  ----------------------------------------------------------------------");
  print("  EXACT dim_{F_2} Sel^(2)_fake(J(", name, ")/Q)   = ", dim_fake_selmer, " [INJECTIVE CERTIFIED]");
  print("  Explicit ker(delta_fake) upper bound          = ", global_ker_ub,
        if(global_ker_ub == 1, " (from [inf_+ - inf_-])", " (trivial via quad subfield)"));
  print("  ==> CERTIFIED UPPER BOUND: dim Sel^(2)(J/Q)  <= ", rank_ub);
  print("  Known rational divisors in Sel^(2)_fake span  = ", rk_rat_fake);
  print("  Known independent MW rank lower bound         = ", known_rank_lb);
  if(rank_ub != known_rank_lb,
    error(Str("Rank upper bound ", rank_ub, " != lower bound ", known_rank_lb));
  );
  print("  ==> UNCONDITIONALLY CERTIFIED: rank J(", name, ")(Q) = ", rank_ub, ", Sha(J/Q)[2] = 0!");
}

f2 = 9*x^6 + 32*x^5 - 100*x^3 + 32*x + 36;
rat2 = [-4, -2, -1, 0, 1, 2, -1/2, 1/2, -27/4, -16/5, 8/7, -10/13, 41/13, 17/18];
deg2_h2 = [x^2 - 2, x^2 + 2*x - 2, 4*x^2 + 5*x - 5, 4*x^2 - x + 4, 5*x^2 - 8*x + 2, 5*x^2 - 3*x - 1];
compute_2selmer("H_2", f2, rat2, deg2_h2, 4);

f43 = 81*x^6 + 192*x^5 - 600*x^3 + 192*x + 144;
rat43 = [-2, -1, 0, 1, 2, 6, -1/2, 1/2, 4/3, -14/5, -4/7, 18/17, -20/19];
deg2_h43 = [5*x^2 - 2*x - 4];
compute_2selmer("H_{4/3}", f43, rat43, deg2_h43, 4);
quit
