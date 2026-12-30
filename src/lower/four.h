// SPDX-License-Identifier: LGPL-3.0-or-later
// Four-direction expansion of the fixed-density exchange, electrostatic, AES and D4 adjoints.
static _Thread_local J *bx;
static _Thread_local J *bcn;
static _Thread_local J *bs;
static void radial(const G *g, int i, int j, J dr) {
  if (i == j)
    return;
  double r = dist(g->x, i, j);
  for (int k = 0; k < 3; k++) {
    J t = over(times(dr, constant(g->x[(3 * i) + k] - g->x[(3 * j) + k])),
               constant(r));
    bx[(3 * i) + k] = plus(bx[(3 * i) + k], t);
    bx[(3 * j) + k] = minus(bx[(3 * j) + k], t);
  }
}

static double ex_general_average(double x, double y, double xi) {
  if ((x == 0.0) || (y == 0.0))
    return 0.0;
  return pow(x * y, xi * 0.5) * pow(2.0 / (x + y), xi - 1.0);
}

static int ex_spin_index(int la, int lb) {
  static const int indx[16] = {1, 2, 3, 4, 2, 5, 6, 7, 3, 6, 8, 9, 4, 7, 9, 10};
  return indx[(la * 4) + lb] - 1;
}

static double ex_rbar(const G *g, int ia, int ib) {
  int za = g->z[ia];
  int zb = g->z[ib];
  double sa = elem[za].rvdw_scale;
  double sb = elem[zb].rvdw_scale;
  return (0.5 * (sa + sb)) * (vd(za, zb) * 1.8897261246204404);
}

static double ex_r0(const G *g, int ia, int ib) {
  return ex_rbar(g, ia, ib) * 1.8897261246204404;
}

static double ex_mfx_kernel(double r, double kap, double etag) {
  double rp = (EX_GEXP == 1.0) ? (r) : (pow(r, EX_GEXP));
  double num =
      EX_FRSCALE + (EX_LRSCALE * erf(EX_OMEGA * r));
  double damp = exp((-kap) * rp);
  double den = r + (damp / etag);
  return num / den;
}

static void *ex_alloc(size_t count, size_t size) {
  if (count == 0)
    count = 1;
  return calloc(count, size);
}

static double four_exchange(const G *g, const J *P, const J *qs, J *vs) {
  if (!g || !P || !qs || !vs)
    return 0.0;
  int nao = g->m;
  int nsh = g->s;
  int nat = g->n;
  if ((((((nao <= 0) || (nsh <= 0)) || (nat <= 0)) || (!g->S)) || (!g->x)) ||
      (!g->z))
    return 0.0;
  size_t nn = ((size_t)nao) * ((size_t)nao);
  size_t nss = ((size_t)nsh) * ((size_t)nsh);
  size_t nat2 = ((size_t)nat) * ((size_t)nat);
  int *lsh = NULL;
  int *ao_shell = NULL;
  int *ao_atom = NULL;
  int *ao_l = NULL;
  int *atom_start = NULL;
  int *atom_end = NULL;
  double *gx_sh = NULL;
  double *kbo = NULL;
  double *gx = NULL;
  double *lam0 = NULL;
  double *kq = NULL;
  double *k1 = NULL;
  J *f = NULL;
  J *rcoef = NULL;
  J *ps = NULL;
  J *sps = NULL;
  J *b = NULL;
  J *x = NULL;
  J *tmp = NULL;
  J *v = NULL;
  J *y2 = NULL;
  J *y3 = NULL;
  J *dlam = NULL;
  J *dr = NULL;
  J energy = constant(0.0);
  int ok = 0;
  lsh = (int *)malloc(((size_t)nsh) * (sizeof(int)));
  ao_shell = (int *)malloc(((size_t)nao) * (sizeof(int)));
  ao_atom = (int *)malloc(((size_t)nao) * (sizeof(int)));
  ao_l = (int *)malloc(((size_t)nao) * (sizeof(int)));
  atom_start = (int *)malloc(((size_t)nat) * (sizeof(int)));
  atom_end = (int *)malloc(((size_t)nat) * (sizeof(int)));
  gx_sh = (double *)ex_alloc(nss, sizeof(double));
  kbo = (double *)ex_alloc(nat2, sizeof(double));
  gx = (double *)ex_alloc(nn, sizeof(double));
  lam0 = (double *)ex_alloc(nn, sizeof(double));
  kq = (double *)ex_alloc((size_t)nao, sizeof(double));
  k1 = (double *)ex_alloc(nn, sizeof(double));
  f = (J *)ex_alloc((size_t)nao, sizeof(J));
  rcoef = (J *)ex_alloc((size_t)nao, sizeof(J));
  ps = (J *)ex_alloc(nn, sizeof(J));
  sps = (J *)ex_alloc(nn, sizeof(J));
  b = (J *)ex_alloc(nn, sizeof(J));
  x = (J *)ex_alloc(nn, sizeof(J));
  tmp = (J *)ex_alloc(nn, sizeof(J));
  v = (J *)ex_alloc((size_t)nsh, sizeof(J));
  y2 = (J *)ex_alloc((size_t)nao, sizeof(J));
  y3 = (J *)ex_alloc((size_t)nao, sizeof(J));
  if ((((((((((((((((((((((!lsh) || (!ao_shell)) || (!ao_atom)) || (!ao_l)) ||
                       (!atom_start)) ||
                      (!atom_end)) ||
                     (!gx_sh)) ||
                    (!kbo)) ||
                   (!gx)) ||
                  (!lam0)) ||
                 (!kq)) ||
                (!k1)) ||
               (!f)) ||
              (!rcoef)) ||
             (!ps)) ||
            (!sps)) ||
           (!b)) ||
          (!x)) ||
         (!tmp)) ||
        (!v)) ||
       (!y2)) ||
      (!y3))
    goto done;
  for (int i = 0; i < nao; ++i)
    ao_shell[i] = -1;

  for (int a = 0; a < nat; ++a) {
    atom_start[a] = -1;
    atom_end[a] = -1;
  }

  for (int t = 0; t < nsh; ++t) {
    int a0 = g->ao[t];
    int a1 = ((t + 1) < nsh) ? (g->ao[t + 1]) : (nao);
    int ia = g->atom[t];
    if (((((((!g->z) || (ia < 0)) || (ia >= nat)) || (a0 < 0)) || (a0 > nao)) ||
         (a1 < a0)) ||
        (a1 > nao))
      goto done;
    int l = SHELL(g, t).l;
    if ((l < 0) || (l > 3))
      goto done;
    lsh[t] = l;
    for (int i = a0; i < a1; ++i) {
      ao_shell[i] = t;
      ao_atom[i] = ia;
      ao_l[i] = l;
    }
  }

  for (int i = 0; i < nao; ++i) {
    if (ao_shell[i] < 0)
      goto done;
    int ia = ao_atom[i];
    if (atom_start[ia] < 0)
      atom_start[ia] = i;
    atom_end[ia] = i + 1;
  }

  int maxblock = 1;
  for (int a = 0; a < nat; ++a) {
    if (atom_start[a] >= 0) {
      int sz = atom_end[a] - atom_start[a];
      if (sz > maxblock)
        maxblock = sz;
    }
  }

  dlam = (J *)ex_alloc(((size_t)maxblock) * ((size_t)maxblock), sizeof(J));
  dr = (J *)ex_alloc((size_t)maxblock, sizeof(J));
  if ((!dlam) || (!dr))
    goto done;
  for (int i = 0; i < nsh; ++i) {
    int ia = g->atom[i];
    int za = g->z[ia];
    int li = lsh[i];
    int ish = g->loc[i];
    double ui = elem[za].sh[ish].lgam_fx * elem[za].gam;
    double xii = elem[za].sh[ish].avg_exp_fx;
    double gi = ex_offdiag[li];
    for (int j = i; j < nsh; ++j) {
      int ja = g->atom[j];
      int zb = g->z[ja];
      int lj = lsh[j];
      int jsh = g->loc[j];
      double uj = elem[zb].sh[jsh].lgam_fx * elem[zb].gam;
      double xij = elem[zb].sh[jsh].avg_exp_fx;
      double gj = ex_offdiag[lj];
      double xi = (xii > xij) ? (xii) : (xij);
      double eta = ex_general_average(ui, uj, xi);
      double gfac = (i == j) ? (EX_ONDIAG) : (sqrt(gi * gj));
      double r = (ia == ja) ? (0.0) : (dist(g->x, ia, ja));
      double kap = 0.0;
      if (ia != ja)
        kap = (EX_HUBBARD_EXP) + (EX_HUBBARD_EXP_R0 * ex_r0(g, ia, ja));
      double val = ex_mfx_kernel(r, kap, eta * gfac);
      gx_sh[(((size_t)i) * nsh) + j] = val;
      gx_sh[(((size_t)j) * nsh) + i] = val;
    }
  }

  for (int i = 0; i < nat; ++i) {
    int zi = g->z[i];
    double ci = fabs(elem[zi].cscale);
    double ri = elem[zi].crad;
    for (int j = 0; j < i; ++j) {
      int zj = g->z[j];
      double cj = fabs(elem[zj].cscale);
      double rj = elem[zj].crad;
      double cbar = 0.5 * (ci + cj);
      double rbar = sqrt(ri * rj);
      double r0 = ex_r0(g, i, j);
      double r = dist(g->x, i, j);
      double arg = ((-(r - rbar)) * 1.8897261246204404) / r0;
      double val = ((-cbar) * 0.5) * (1.0 + erf(arg));
      kbo[(((size_t)i) * nat) + j] = val;
      kbo[(((size_t)j) * nat) + i] = val;
    }
  }

  for (int m = 0; m < nao; ++m) {
    int sm = ao_shell[m];
    int am = ao_atom[m];
    int lm = ao_l[m];
    int za = g->z[am];
    kq[m] = ex_kq[lm];
    for (int k = 0; k < nao; ++k) {
      size_t mk = (((size_t)m) * nao) + k;
      int sk = ao_shell[k];
      int ak = ao_atom[k];
      int lk = ao_l[k];
      double gv = gx_sh[(((size_t)sm) * nsh) + sk];
      double kv = kbo[(((size_t)am) * nat) + ak];
      gx[mk] = gv;
      k1[mk] = ((-0.125) * gv) + (0.5 * kv);
      if (am == ak)
        lam0[mk] = EX_FRSCALE_ONSITE * ONECX[za - 1][ex_spin_index(lm, lk)];
      else
        lam0[mk] = 0.0;
    }
  }

  for (int m = 0; m < nao; ++m) {
    f[m] = times(constant(kq[m]), qs[ao_shell[m]]);
  }

  for (int m = 0; m < nao; ++m) {
    int l = ao_l[m];
    if (l >= 1)
      rcoef[m] = over(times(constant(lam0[(((size_t)m) * nao) + m]),
                            minus(constant(1.0), f[m])),
                      constant(2.0 * ((2 * l) + 1)));
    else
      rcoef[m] = constant(0.0);
  }

  jright(nao, P, g->S, ps);
  jleft(nao, g->S, ps, sps);
  energy = constant(0.0);
  for (int m = 0; m < nao; ++m) {
    for (int k = 0; k < nao; ++k) {
      size_t mk = (((size_t)m) * nao) + k;
      size_t km = (((size_t)k) * nao) + m;
      double a1 = k1[mk];
      J a2 = constant((-0.125) * gx[mk]);
      J pkm = ps[km];
      J t1 = times(ps[mk], pkm);
      J t2 = times(P[mk], sps[mk]);
      energy = plus(energy, plus(times(constant(a1), t1), times(a2, t2)));
      b[mk] = times(constant(a1), pkm);
      x[mk] = times(a2, P[mk]);
    }
  }

  for (int a = 0; a < nat; ++a) {
    int i0 = atom_start[a];
    int i1 = atom_end[a];
    if (i0 < 0)
      continue;
    int na = i1 - i0;
    memset(dlam, 0, (((size_t)na) * ((size_t)na)) * (sizeof(J)));
    memset(dr, 0, ((size_t)na) * (sizeof(J)));
    for (int mm = 0; mm < na; ++mm) {
      int m = i0 + mm;
      int sm = ao_shell[m];
      size_t mmidx = (((size_t)m) * nao) + m;
      J dpm = P[mmidx];
      J dspm = ps[mmidx];
      J y1m = constant(0.0);
      J y2m = constant(0.0);
      J y3m = constant(0.0);
      for (int kk = 0; kk < na; ++kk) {
        int k = i0 + kk;
        size_t mk = (((size_t)m) * nao) + k;
        size_t kkidx = (((size_t)k) * nao) + k;
        double l0 = lam0[mk];
        J lam =
            (l0 != 0.0 ? times(constant(l0),
                               minus(constant(1.0),
                                     times(constant(0.5), plus(f[m], f[k]))))
                       : constant(0.0));
        int same = ao_shell[k] == sm;
        J rr = (same ? times(constant(0.25), rcoef[m]) : constant(0.0));
        J pkm = ps[(((size_t)k) * nao) + m];
        J t1 = times(ps[mk], pkm);
        J t2 = times(P[mk], sps[mk]);
        J t3 = times(ps[mk], ps[mk]);
        J a3 = over(minus(constant(0), lam), constant(16.0));
        J a2 = plus(rr, a3);
        energy = plus(energy,
                      plus(plus(times(rr, t1), times(a2, t2)), times(a3, t3)));
        b[mk] = plus(b[mk], plus(times(rr, pkm), times(a3, ps[mk])));
        x[mk] = plus(x[mk], times(a2, P[mk]));
        if (l0 != 0.0) {
          y1m = plus(y1m, times(lam, P[kkidx]));
          y2m = plus(y2m, times(lam, ps[kkidx]));
          y3m = plus(y3m, times(lam, sps[kkidx]));
          dlam[(((size_t)mm) * na) + kk] =
              over(minus(constant(0),
                         plus(plus(plus(t2, t3), times(dpm, sps[kkidx])),
                              times(dspm, ps[kkidx]))),
                   constant(16.0));
        }
        if (same)
          dr[mm] = plus(dr[mm], times(constant(0.25), plus(t1, t2)));
      }

      energy = minus(energy, over(plus(times(dpm, y3m), times(dspm, y2m)),
                                  constant(16.0)));
      x[mmidx] = minus(x[mmidx], over(y1m, constant(16.0)));
      y2[m] = y2m;
      y3[m] = y3m;
    }

    for (int mm = 0; mm < na; ++mm) {
      int m = i0 + mm;
      int sm = ao_shell[m];
      for (int kk = 0; kk < na; ++kk) {
        int k = i0 + kk;
        size_t mk = (((size_t)m) * nao) + k;
        double l0 = lam0[mk];
        if (l0 != 0.0) {
          J dl_mk = dlam[(((size_t)mm) * na) + kk];
          J dl_km = dlam[(((size_t)kk) * na) + mm];
          v[sm] = minus(
              v[sm], times(constant((0.5 * l0) * kq[m]), plus(dl_mk, dl_km)));
        }
      }

      int l = ao_l[m];
      if (l >= 1) {
        v[sm] = minus(
            v[sm],
            over(times(times(dr[mm], constant(lam0[(((size_t)m) * nao) + m])),
                       constant(kq[m])),
                 constant(2.0 * ((2 * l) + 1))));
      }
    }
  }

  {
    for (int i = 0; i < nsh; i++)
      for (int j = 0; j < i; j++) {
        int a = g->atom[i];
        int c = g->atom[j];
        if (a == c)
          continue;
        int za = g->z[a];
        int zc = g->z[c];
        const Sh *h = &elem[za].sh[g->loc[i]];
        const Sh *l = &elem[zc].sh[g->loc[j]];
        double xi =
            (h->avg_exp_fx > l->avg_exp_fx) ? (h->avg_exp_fx) : (l->avg_exp_fx);
        double eta = ex_general_average(h->lgam_fx * elem[za].gam,
                                        l->lgam_fx * elem[zc].gam, xi) *
                     sqrt(ex_offdiag[h->l] * ex_offdiag[l->l]);
        double r = dist(g->x, a, c);
        double r0 = ex_r0(g, a, c);
        double kap = (EX_HUBBARD_EXP) + (EX_HUBBARD_EXP_R0 * r0);
        double damp = exp((-kap) * (EX_GEXP == 1 ? r : pow(r,EX_GEXP))) / eta;
        double slope = EX_GEXP == 1 ? kap : kap * EX_GEXP * pow(r,EX_GEXP-1);
        double dg =
            (((((2 * EX_LRSCALE) * EX_OMEGA) /
               1.772453850905516) *
              exp((((-EX_OMEGA) * EX_OMEGA) * r) * r)) -
             (gx_sh[(i * nsh) + j] * (1 - (slope * damp)))) /
            (r + damp);
        double arg = ((-(r - sqrt(elem[za].crad * elem[zc].crad))) *
                      1.8897261246204404) /
                     r0;
        double dk = ((((.5 * (fabs(elem[za].cscale) + fabs(elem[zc].cscale))) *
                       1.8897261246204404) /
                      r0) /
                     1.772453850905516) *
                    exp((-arg) * arg);
        J bar = constant(0);
        for (int u = g->ao[i]; u < g->ao[i + 1]; u++)
          for (int v0 = g->ao[j]; v0 < g->ao[j + 1]; v0++) {
            int h0 = (u * nao) + v0;
            int h1 = (v0 * nao) + u;
            bar = plus(
                bar,
                minus(times(times(constant(dk - (.25 * dg)), ps[h0]), ps[h1]),
                      times(times(constant(.25 * dg), P[h0]), sps[h0])));
          }

        radial(g, a, c, bar);
      }

    for (int i = 0; i < nao; i++)
      for (int j = 0; j < nao; j++)
        sps[(i * nao) + j] = ps[(j * nao) + i];

    ex_matmul(nao, x, sps, tmp);
    for (size_t i = 0; i < nn; i++)
      bs[i] = plus(bs[i], tmp[i]);

    jleft(nao, g->S, x, tmp);
    for (size_t i = 0; i < nn; i++)
      tmp[i] = plus(tmp[i], times(constant(2), b[i]));

    for (int i = 0; i < nao; i++)
      tmp[(i * nao) + i] = minus(tmp[(i * nao) + i], over(y2[i], constant(8)));

    ex_matmul(nao, P, tmp, ps);
    for (size_t i = 0; i < nn; i++)
      bs[i] = plus(bs[i], ps[i]);

    for (int t = 0; t < nsh; t++)
      vs[t] = plus(vs[t], v[t]);

    ok = 1;
    goto done;
  }
done:
  free(lsh);

  free(ao_shell);
  free(ao_atom);
  free(ao_l);
  free(atom_start);
  free(atom_end);
  free(gx_sh);
  free(kbo);
  free(gx);
  free(lam0);
  free(kq);
  free(k1);
  free(f);
  free(rcoef);
  free(ps);
  free(sps);
  free(b);
  free(x);
  free(tmp);
  free(v);
  free(y2);
  free(y3);
  free(dlam);
  free(dr);
  return ((ok ? energy : constant(NAN))).r;
}

static const double SQRTPI = 1.772453850905516;
static const double AATOAA = 1.8897261246204404;
inline static double sqrt_cn(double cn) { return sqrt(cn + 1e-12) - 1e-6; }

inline static J first_order_g(J q) {
  J a = minus(q, constant(SPLIT_OFFSET));
  J b = plus(q, constant(SPLIT_OFFSET));
  return times(constant(0.5),
               plus(constant(2.0),
                    times(constant(SPLIT_SLOPE), plus(erfJ(a), erfJ(b)))));
}

inline static J first_order_g1(J q) {
  J a = minus(q, constant(SPLIT_OFFSET));
  J b = plus(q, constant(SPLIT_OFFSET));
  return over(
      times(constant(SPLIT_SLOPE), plus(expJ(times(minus(constant(0), a), a)),
                                        expJ(times(minus(constant(0), b), b)))),
      constant(SQRTPI));
}

inline static double rep_kpen(int z) {
  return (z <= 2) ? (REP_K2LIGHT) : (REP_K2);
}

inline static double pair_rvdw(const G *g, int i, int j) {
  int za = g->z[i];
  int zb = g->z[j];
  double s = elem[za].rvdw_scale + elem[zb].rvdw_scale;
  return ((0.5 * s) * vd(za, zb)) * AATOAA;
}

static double four_electro(const G *g, const J *qs, J *vs) {
  if (((!g) || (g->n <= 0)) || (g->s <= 0))
    return 0.0;
  const int nat = g->n;
  const int nsh = g->s;
  const size_t nat_sz = (size_t)nat;
  const size_t nsh_sz = (size_t)nsh;
  const size_t total = ((6 * nat_sz) + (9 * nsh_sz)) + ((2 * nsh_sz) * nsh_sz);
  J *buf = calloc(total, sizeof(J));
  if (!buf)
    return NAN;
  J *ptr = buf;
  J *qa = ptr;
  ptr += nat_sz;
  double *fcn = (double *)ptr;
  ptr += nat_sz;
  J *gval = ptr;
  ptr += nat_sz;
  J *dgval = ptr;
  ptr += nat_sz;
  J *muq = ptr;
  ptr += nat_sz;
  J *vrep = ptr;
  ptr += nat_sz;
  double *mu = (double *)ptr;
  ptr += nsh_sz;
  double *uval = (double *)ptr;
  ptr += nsh_sz;
  double *refr = (double *)ptr;
  ptr += nsh_sz;
  double *gam3 = (double *)ptr;
  ptr += nsh_sz;
  double *gam4 = (double *)ptr;
  ptr += nsh_sz;
  J *gq = ptr;
  ptr += nsh_sz;
  double *gr = (double *)ptr;
  ptr += nsh_sz;
  J *tq = ptr;
  ptr += nsh_sz;
  J *w3 = ptr;
  ptr += nsh_sz;
  double *gamma = (double *)ptr;
  ptr += nsh_sz * nsh_sz;
  double *tau = (double *)ptr;
  for (int t = 0; t < nsh; ++t)
    qa[g->atom[t]] = plus(qa[g->atom[t]], qs[t]);

  for (int a = 0; a < nat; ++a) {
    fcn[a] = sqrt_cn(g->cn[a]);
    J q = qa[a];
    gval[a] = first_order_g(q);
    dgval[a] = first_order_g1(q);
  }

  for (int t = 0; t < nsh; ++t) {
    int a = g->atom[t];
    int z = g->z[a];
    const El *e = &elem[z];
    const Sh *sh = &e->sh[g->loc[t]];
    mu[t] = sh->ipea * (1.0 + (e->ipea_cn * fcn[a]));
    uval[t] = (sh->lgam * e->gam) * (1.0 + (e->gam_cn * fcn[a]));
    refr[t] = sh->refocc - sh->zeffsh;
    gam3[t] = e->gam3 * KSH3[sh->l];
    gam4[t] = ((e->gam4 != 0.0) ? (e->gam4) : (K4_FALLBACK)) * KSH4[sh->l];
    muq[a] = plus(muq[a], times(constant(mu[t]), qs[t]));
  }

  if (bx)
    for (int i = 0; i < nsh; i++) {
      int a = g->atom[i];
      const El *e = &elem[g->z[a]];
      bcn[a] = plus(
          bcn[a], over(times(times(constant(e->sh[g->loc[i]].ipea * e->ipea_cn),
                                   gval[a]),
                             qs[i]),
                       constant(2 * sqrt(g->cn[a] + 1e-12))));
    }

  for (int i = 0; i < nsh; ++i) {
    int ai = g->atom[i];
    for (int j = 0; j < nsh; ++j) {
      int aj = g->atom[j];
      int same = ai == aj;
      double r = (same) ? (0.0) : (dist(g->x, ai, aj));
      double eta = 2.0 / ((1.0 / uval[i]) + (1.0 / uval[j]));
      double ex = exp((-HUBBARD_EXP) * r);
      size_t ij = (((size_t)i) * nsh_sz) + ((size_t)j);
      gamma[ij] = 1.0 / (r + (ex / eta));
      if (same) {
        tau[ij] = ((-K3_ONSITE) * eta) * eta;
      } else {
        double x = r / eta;
        tau[ij] = ((K3_OFFSITE * x) * (1.0 - ((0.5 * K3_TEXP) * x))) *
                  exp((-K3_TEXP) * x);
      }
      if (bx) {
        J bg = times(qs[i], plus(times(constant(.5), qs[j]),
                                 constant((same) ? (0) : (refr[j]))));
        J bt = over(times(times(times(qs[i], qs[i]), constant(gam3[i])), qs[j]),
                    constant(3));
        J be = over(
            times(times(times(bg, constant(gamma[ij])), constant(gamma[ij])),
                  constant(ex)),
            constant(eta * eta));
        if (same)
          be = minus(be, times(constant((2 * K3_ONSITE) * eta), bt));
        else {
          double t = (K3_TEXP * r) / eta;
          J dr = over(times(times(times(bt, constant(K3_OFFSITE)),
                                  constant((1 - (2 * t)) + ((.5 * t) * t))),
                            constant(exp(-t))),
                      constant(eta));
          be = minus(be, over(times(dr, constant(r)), constant(eta)));
          radial(g, ai, aj,
                 minus(dr, times(times(times(bg, constant(gamma[ij])),
                                       constant(gamma[ij])),
                                 constant(1 - ((HUBBARD_EXP * ex) / eta)))));
        }
        for (int k = 0; k < 2; k++) {
          int h = (k) ? (i) : (j);
          int a = g->atom[h];
          const El *e = &elem[g->z[a]];
          bcn[a] = plus(
              bcn[a],
              over(times(times(times(over(times(times(be, constant(eta)),
                                                constant(eta)),
                                          constant((2 * uval[h]) * uval[h])),
                                     constant(e->sh[g->loc[h]].lgam)),
                               constant(e->gam)),
                         constant(e->gam_cn)),
                   constant(2 * sqrt(g->cn[a] + 1e-12))));
        }
      }
    }
  }

  for (int i = 0; i < nsh; ++i) {
    int ai = g->atom[i];
    J sg = constant(0.0);
    double sr = 0.0;
    J st = constant(0.0);
    for (int j = 0; j < nsh; ++j) {
      size_t ij = (((size_t)i) * nsh_sz) + ((size_t)j);
      double gij = gamma[ij];
      sg = plus(sg, times(constant(gij), qs[j]));
      if (g->atom[j] != ai)
        sr += gij * refr[j];
      st = plus(st, times(constant(tau[ij]), qs[j]));
    }

    gq[i] = sg;
    gr[i] = sr;
    tq[i] = st;
    w3[i] = times(times(qs[i], qs[i]), constant(gam3[i]));
  }

  J energy = constant(0.0);
  for (int i = 0; i < nsh; ++i) {
    int ai = g->atom[i];
    J qi = qs[i];
    J q2 = times(qi, qi);
    energy = plus(energy, times(times(constant(mu[i]), gval[ai]), qi));
    energy = plus(energy, plus(times(times(constant(0.5), qi), gq[i]),
                               times(qi, constant(gr[i]))));
    energy = plus(energy, over(times(times(q2, constant(gam3[i])), tq[i]),
                               constant(3.0)));
    energy = plus(
        energy, over(times(times(constant(gam4[i]), q2), q2), constant(24.0)));
  }

  for (int a = 0; a < nat; ++a) {
    int za = g->z[a];
    const El *ea = &elem[za];
    double ala = ea->arep * (1.0 + (ea->rep_cn * fcn[a]));
    for (int b = a + 1; b < nat; ++b) {
      int zb = g->z[b];
      const El *eb = &elem[zb];
      double r = dist(g->x, a, b);
      if ((!(r > 1e-12)) || (r > REP_CUTOFF))
        continue;
      double alb = eb->arep * (1.0 + (eb->rep_cn * fcn[b]));
      double alpha = (ala * alb) / (ala + alb);
      double x = r + sqrt(ea->rep_roffset * eb->rep_roffset);
      double x_main = (REP_KEXP == 1.5) ? (x * sqrt(x)) : (pow(x, REP_KEXP));
      double x_short =
          (REP_KEXP_SHORT == 2.0) ? (x * x) : (pow(x, REP_KEXP_SHORT));
      double damp = exp((-alpha) * x_main) +
                    (REP_K_S * exp(((-REP_ALPHA_SHORT) * alpha) * x_short));
      double k1 = 0.5 * (ea->rep_k1 + eb->rep_k1);
      double kp = 0.5 * (rep_kpen(za) + rep_kpen(zb));
      double rv = pair_rvdw(g, a, b);
      double t = rv / r;
      double t2 = t * t;
      double poly = (((1.0 + (k1 / r)) + (kp * t2)) + ((REP_K3 * t2) * t)) +
                    ((REP_K4 * t2) * t2);
      double m = damp * poly;
      J zA = times(constant(ea->zeff),
                   minus(constant(1.0), times(constant(ea->rep_q), qa[a])));
      J zB = times(constant(eb->zeff),
                   minus(constant(1.0), times(constant(eb->rep_q), qa[b])));
      energy = plus(energy, times(times(zA, zB), constant(m)));
      if (bx) {
        double v = exp((-alpha) * x_main);
        double u = REP_K_S * exp(((-REP_ALPHA_SHORT) * alpha) * x_short);
        J ba =
            times(times(times(minus(constant(0), zA), zB), constant(poly)),
                  constant((v * x_main) + ((u * REP_ALPHA_SHORT) * x_short)));
        bcn[a] =
            plus(bcn[a], over(times(times(over(times(times(ba, constant(alpha)),
                                                     constant(alpha)),
                                               constant(ala * ala)),
                                          constant(ea->arep)),
                                    constant(ea->rep_cn)),
                              constant(2 * sqrt(g->cn[a] + 1e-12))));
        bcn[b] =
            plus(bcn[b], over(times(times(over(times(times(ba, constant(alpha)),
                                                     constant(alpha)),
                                               constant(alb * alb)),
                                          constant(eb->arep)),
                                    constant(eb->rep_cn)),
                              constant(2 * sqrt(g->cn[b] + 1e-12))));
        radial(g, a, b,
               times(times(minus(constant(0), zA), zB),
                     constant((((poly * alpha) *
                                (((v * x_main) * REP_KEXP) +
                                 (((u * REP_ALPHA_SHORT) * x_short) *
                                  REP_KEXP_SHORT))) /
                               x) +
                              ((damp * ((((k1 / r) + ((2 * kp) * t2)) +
                                         (((3 * REP_K3) * t2) * t)) +
                                        (((4 * REP_K4) * t2) * t2))) /
                               r))));
      }
      vrep[a] =
          plus(vrep[a], times(times(constant((-ea->zeff) * ea->rep_q), zB),
                              constant(m)));
      vrep[b] =
          plus(vrep[b], times(times(constant((-eb->zeff) * eb->rep_q), zA),
                              constant(m)));
    }
  }

  for (int i = 0; i < nsh; ++i) {
    int ai = g->atom[i];
    J qi = qs[i];
    J vi = plus(times(constant(mu[i]), gval[ai]), times(muq[ai], dgval[ai]));
    vi = plus(vi, plus(gq[i], constant(gr[i])));
    J tw = constant(0.0);
    for (int j = 0; j < nsh; ++j)
      tw = plus(tw, times(w3[j],
                          constant(tau[(((size_t)i) * nsh_sz) + ((size_t)j)])));

    vi = plus(
        vi, over(plus(times(times(times(constant(2.0), qi), constant(gam3[i])),
                            tq[i]),
                      tw),
                 constant(3.0)));
    vi = plus(vi, over(times(times(times(constant(gam4[i]), qi), qi), qi),
                       constant(6.0)));
    vi = plus(vi, vrep[ai]);
    vs[i] = plus(vs[i], vi);
  }

  free(buf);
  return (energy).r;
}

static double four_aes(const G *g, const J *qa, const J *d, const J *quad,
                       J *va, J *vdip, J *vquad) {
  if ((!g) || (g->n <= 0))
    return 0.0;
  const int nat = g->n;
  const size_t nat_sz = (size_t)nat;
  double *buf = malloc((2 * nat_sz) * (sizeof(double)));
  if (!buf)
    return NAN;
  double *fcn = buf;
  double *cscale = fcn + nat_sz;
  J *dsc = calloc(3 * nat_sz, sizeof(J));
  if (!dsc) {
    free(buf);
    return NAN;
  }
  for (int a = 0; a < nat; ++a) {
    int z = g->z[a];
    fcn[a] = sqrt_cn(g->cn[a]);
    cscale[a] = 1.0 + (elem[z].aes_dip_scale * fcn[a]);
    for (int x = 0; x < 3; ++x)
      dsc[(3 * a) + x] = times(constant(cscale[a]), d[(3 * a) + x]);
  }

  const double w6[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
  J energy = constant(0.0);
  for (int i = 1; i < nat; ++i) {
    const J *di = dsc + (3 * i);
    const J *qi = quad + (6 * i);
    J Qi[3][3] = {
        {qi[0], qi[1], qi[3]}, {qi[1], qi[2], qi[4]}, {qi[3], qi[4], qi[5]}};
    for (int j = 0; j < i; ++j) {
      double r[3] = {g->x[(3 * j) + 0] - g->x[(3 * i) + 0],
                     g->x[(3 * j) + 1] - g->x[(3 * i) + 1],
                     g->x[(3 * j) + 2] - g->x[(3 * i) + 2]};
      double r2 = ((r[0] * r[0]) + (r[1] * r[1])) + (r[2] * r[2]);
      if (!(r2 > 0.0))
        continue;
      double rr_len = sqrt(r2);
      double rbar = pair_rvdw(g, i, j);
      double invr3 = 1.0 / (rr_len * r2);
      double invr5 = invr3 / r2;
      double invr7 = invr5 / r2;
      double invr9 = invr7 / r2;
      double invpow[4] = {invr3, invr5, invr7, invr9};
      double gk[4];
      for (int n = 0; n < 4; ++n) {
        double damp = 1.0 - erf((-AES_KEXP[n]) * (rr_len - rbar));
        gk[n] = ((0.5 * AES_KDMP[n]) * damp) * invpow[n];
      }

      double g3 = gk[0];
      double g5 = gk[1];
      double g7 = gk[2];
      double g9 = gk[3] / 3.0;
      const J *dj = dsc + (3 * j);
      const J *qj_raw = quad + (6 * j);
      J Qj[3][3] = {{qj_raw[0], qj_raw[1], qj_raw[3]},
                    {qj_raw[1], qj_raw[2], qj_raw[4]},
                    {qj_raw[3], qj_raw[4], qj_raw[5]}};
      J qir[3];
      J qjr[3];
      J Qidj[3];
      J Qjdi[3];
      for (int x = 0; x < 3; ++x) {
        qir[x] = plus(plus(times(Qi[x][0], constant(r[0])),
                           times(Qi[x][1], constant(r[1]))),
                      times(Qi[x][2], constant(r[2])));
        qjr[x] = plus(plus(times(Qj[x][0], constant(r[0])),
                           times(Qj[x][1], constant(r[1]))),
                      times(Qj[x][2], constant(r[2])));
        Qidj[x] = plus(plus(times(Qi[x][0], dj[0]), times(Qi[x][1], dj[1])),
                       times(Qi[x][2], dj[2]));
        Qjdi[x] = plus(plus(times(Qj[x][0], di[0]), times(Qj[x][1], di[1])),
                       times(Qj[x][2], di[2]));
      }

      J rqir = plus(
          plus(times(constant(r[0]), qir[0]), times(constant(r[1]), qir[1])),
          times(constant(r[2]), qir[2]));
      J rqjr = plus(
          plus(times(constant(r[0]), qjr[0]), times(constant(r[1]), qjr[1])),
          times(constant(r[2]), qjr[2]));
      J dir =
          plus(plus(times(constant(r[0]), di[0]), times(constant(r[1]), di[1])),
               times(constant(r[2]), di[2]));
      J djr =
          plus(plus(times(constant(r[0]), dj[0]), times(constant(r[1]), dj[1])),
               times(constant(r[2]), dj[2]));
      J rQidj = plus(
          plus(times(constant(r[0]), Qidj[0]), times(constant(r[1]), Qidj[1])),
          times(constant(r[2]), Qidj[2]));
      J rQjdi = plus(
          plus(times(constant(r[0]), Qjdi[0]), times(constant(r[1]), Qjdi[1])),
          times(constant(r[2]), Qjdi[2]));
      J di_dj = plus(plus(times(di[0], dj[0]), times(di[1], dj[1])),
                     times(di[2], dj[2]));
      J qir_qjr = plus(plus(times(qir[0], qjr[0]), times(qir[1], qjr[1])),
                       times(qir[2], qjr[2]));
      J trQ = constant(0.0);
      for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
          trQ = plus(trQ, times(Qi[a][b], Qj[a][b]));

      J chi = qa[i];
      J chj = qa[j];
      J e_qd = minus(times(chj, dir), times(chi, djr));
      J e_qq = plus(times(chj, rqir), times(chi, rqjr));
      J e_dd = minus(times(di_dj, constant(r2)),
                     times(times(constant(3.0), djr), dir));
      J e_dq = minus(minus(times(times(constant(5.0), rqir), djr),
                           times(times(constant(2.0), rQidj), constant(r2))),
                     minus(times(times(constant(5.0), dir), rqjr),
                           times(times(constant(2.0), rQjdi), constant(r2))));
      J e_q2 = plus(
          minus(times(times(constant(35.0), rqir), rqjr),
                times(times(constant(20.0), qir_qjr), constant(r2))),
          times(times(times(constant(3.0), trQ), constant(r2)), constant(r2)));
      energy =
          plus(energy, plus(minus(plus(times(e_qd, constant(g3)),
                                       times(plus(e_qq, e_dd), constant(g5))),
                                  times(e_dq, constant(g7))),
                            times(e_q2, constant(g9))));
      if (bx) {
        J h[4] = {e_qd, plus(e_qq, e_dd), minus(constant(0), e_dq),
                  over(e_q2, constant(3))};
        J dr = constant(0);
        for (int k = 0; k < 4; k++) {
          double t = AES_KEXP[k] * (rr_len - rbar);
          dr = plus(
              dr,
              times(h[k], constant(((((AES_KDMP[k] * AES_KEXP[k]) * invpow[k]) *
                                     exp((-t) * t)) /
                                    SQRTPI) -
                                   (((3 + (2 * k)) * gk[k]) / rr_len))));
        }

        radial(g, i, j, dr);
        for (int k = 0; k < 3; k++) {
          J v = constant(0);
          for (int t = 0; t < 3; t++)
            v = plus(v, plus(times(Qi[k][t], qjr[t]), times(Qj[k][t], qir[t])));

          J u = plus(
              minus(
                  plus(times(minus(times(chj, di[k]), times(chi, dj[k])),
                             constant(g3)),
                       times(minus(times(constant(2),
                                         plus(plus(times(chj, qir[k]),
                                                   times(chi, qjr[k])),
                                              times(di_dj, constant(r[k])))),
                                   times(constant(3), plus(times(djr, di[k]),
                                                           times(dir, dj[k])))),
                             constant(g5))),
                  times(
                      minus(
                          minus(
                              times(constant(5),
                                    minus(minus(plus(times(times(constant(2),
                                                                 qir[k]),
                                                           djr),
                                                     times(rqir, dj[k])),
                                                times(di[k], rqjr)),
                                          times(times(constant(2), dir),
                                                qjr[k]))),
                              times(times(constant(2), minus(Qidj[k], Qjdi[k])),
                                    constant(r2))),
                          times(times(constant(4), minus(rQidj, rQjdi)),
                                constant(r[k]))),
                      constant(g7))),
              times(plus(minus(times(constant(70), plus(times(qir[k], rqjr),
                                                        times(rqir, qjr[k]))),
                               times(constant(20),
                                     plus(times(v, constant(r2)),
                                          times(times(constant(2), qir_qjr),
                                                constant(r[k]))))),
                         times(times(times(constant(12), trQ), constant(r2)),
                               constant(r[k]))),
                    constant(g9)));
          bx[(3 * j) + k] = plus(bx[(3 * j) + k], u);
          bx[(3 * i) + k] = minus(bx[(3 * i) + k], u);
        }
      }
      double rr6[6] = {r[0] * r[0],         (2.0 * r[0]) * r[1], r[1] * r[1],
                       (2.0 * r[0]) * r[2], (2.0 * r[1]) * r[2], r[2] * r[2]};
      J rdj[6] = {
          times(constant(r[0]), dj[0]),
          plus(times(constant(r[0]), dj[1]), times(constant(r[1]), dj[0])),
          times(constant(r[1]), dj[1]),
          plus(times(constant(r[0]), dj[2]), times(constant(r[2]), dj[0])),
          plus(times(constant(r[1]), dj[2]), times(constant(r[2]), dj[1])),
          times(constant(r[2]), dj[2])};
      J rdi[6] = {
          times(constant(r[0]), di[0]),
          plus(times(constant(r[0]), di[1]), times(constant(r[1]), di[0])),
          times(constant(r[1]), di[1]),
          plus(times(constant(r[0]), di[2]), times(constant(r[2]), di[0])),
          plus(times(constant(r[1]), di[2]), times(constant(r[2]), di[1])),
          times(constant(r[2]), di[2])};
      J rqj[6] = {
          times(constant(r[0]), qjr[0]),
          plus(times(constant(r[0]), qjr[1]), times(constant(r[1]), qjr[0])),
          times(constant(r[1]), qjr[1]),
          plus(times(constant(r[0]), qjr[2]), times(constant(r[2]), qjr[0])),
          plus(times(constant(r[1]), qjr[2]), times(constant(r[2]), qjr[1])),
          times(constant(r[2]), qjr[2])};
      J rqi[6] = {
          times(constant(r[0]), qir[0]),
          plus(times(constant(r[0]), qir[1]), times(constant(r[1]), qir[0])),
          times(constant(r[1]), qir[1]),
          plus(times(constant(r[0]), qir[2]), times(constant(r[2]), qir[0])),
          plus(times(constant(r[1]), qir[2]), times(constant(r[2]), qir[1])),
          times(constant(r[2]), qir[2])};
      va[j] = plus(va[j],
                   plus(times(dir, constant(g3)), times(rqir, constant(g5))));
      va[i] = plus(va[i], plus(times(minus(constant(0), djr), constant(g3)),
                               times(rqjr, constant(g5))));
      double ci = cscale[i];
      double cj = cscale[j];
      for (int x = 0; x < 3; ++x) {
        J vdi = plus(plus(times(times(chj, constant(r[x])), constant(g3)),
                          times(minus(times(dj[x], constant(r2)),
                                      times(constant(3.0 * r[x]), djr)),
                                constant(g5))),
                     times(minus(times(constant(5.0 * r[x]), rqjr),
                                 times(constant(2.0 * r2), qjr[x])),
                           constant(g7)));
        J vdj =
            minus(plus(times(times(minus(constant(0), chi), constant(r[x])),
                             constant(g3)),
                       times(minus(times(di[x], constant(r2)),
                                   times(constant(3.0 * r[x]), dir)),
                             constant(g5))),
                  times(minus(times(times(constant(5.0), rqir), constant(r[x])),
                              times(constant(2.0 * r2), qir[x])),
                        constant(g7)));
        if (bx) {
          bcn[i] =
              plus(bcn[i], over(times(times(vdi, d[(3 * i) + x]),
                                      constant(elem[g->z[i]].aes_dip_scale)),
                                constant(2 * sqrt(g->cn[i] + 1e-12))));
          bcn[j] =
              plus(bcn[j], over(times(times(vdj, d[(3 * j) + x]),
                                      constant(elem[g->z[j]].aes_dip_scale)),
                                constant(2 * sqrt(g->cn[j] + 1e-12))));
        }
        vdip[(3 * i) + x] = plus(vdip[(3 * i) + x], times(constant(ci), vdi));
        vdip[(3 * j) + x] = plus(vdip[(3 * j) + x], times(constant(cj), vdj));
      }

      for (int c = 0; c < 6; ++c) {
        J vqi = plus(
            minus(times(times(chj, constant(rr6[c])), constant(g5)),
                  times(minus(times(constant(5.0 * rr6[c]), djr),
                              times(constant(2.0 * r2), rdj[c])),
                        constant(g7))),
            times(plus(minus(times(constant(35.0 * rr6[c]), rqjr),
                             times(constant(20.0 * r2), rqj[c])),
                       times(constant(((3.0 * r2) * r2) * w6[c]), qj_raw[c])),
                  constant(g9)));
        J vqj =
            plus(plus(times(times(chi, constant(rr6[c])), constant(g5)),
                      times(minus(times(constant(5.0 * rr6[c]), dir),
                                  times(constant(2.0 * r2), rdi[c])),
                            constant(g7))),
                 times(plus(minus(times(constant(35.0 * rr6[c]), rqir),
                                  times(constant(20.0 * r2), rqi[c])),
                            times(constant(((3.0 * r2) * r2) * w6[c]), qi[c])),
                       constant(g9)));
        vquad[(6 * i) + c] = plus(vquad[(6 * i) + c], vqi);
        vquad[(6 * j) + c] = plus(vquad[(6 * j) + c], vqj);
      }
    }
  }

  free(dsc);
  free(buf);
  return (energy).r;
}

static void d4mix(int a, int b, double cn, double *p, double *dp) {
  double w[7] = {0};
  double dw[7] = {0};
  double norm = 0;
  int best = 0;
  for (int j = 0; j < 7; j++) {
    if (!ngw[a][j])
      continue;
    if (cnr[(7 * a) + j] > cnr[(7 * a) + best])
      best = j;
    double x = cn - cnr[(7 * a) + j];
    double t = wf[(103 * b) + a];
    for (int k = 1; k <= ngw[a][j]; k++) {
      double v = exp((((-k) * t) * x) * x);
      w[j] += v;
      dw[j] -= (((2 * k) * t) * x) * v;
    }

    norm += w[j];
  }

  for (int l = 0; l < 23; l++) {
    p[l] = (dp[l] = 0);
    if (norm < 1e-300) {
      p[l] = pol[a][best][l];
      continue;
    }
    for (int j = 0; j < 7; j++)
      p[l] += (w[j] * pol[a][j][l]) / norm;

    for (int j = 0; j < 7; j++)
      dp[l] += (dw[j] * (pol[a][j][l] - p[l])) / norm;
  }
}

static double four_dispdual(const G *g, const J *q, J *va) {
  int n = g->n;
  J *buf = calloc(((4 * n) * n) + (6 * n), sizeof(J));
  if (!buf)
    return NAN;
  J *r = buf;
  J *b = r + (n * n);
  J *bb = b + (n * n);
  J *br = bb + (n * n);
  J *cn = br + (n * n);
  J *s = cn + n;
  J *ds = s + n;
  J *s0 = ds + n;
  J *bc = s0 + n;
  for (int i = 0; i < n; i++) {
    int a = g->z[i] - 1;
    J t = tanhD(plus(times(constant(th[a][2]), q[i]), constant(th[a][3])));
    s[i] = plus(constant(th[a][0]), times(constant(th[a][1]), t));
    ds[i] =
        times(constant(th[a][1] * th[a][2]), minus(constant(1), mulD(t, t)));
    s0[i] = constant(th[a][0] + (th[a][1] * tanh(th[a][3])));
    for (int j = 0; j < i; j++) {
      double x = (constant(dist(g->x, i, j))).r;
      double u = rc[a] + rc[g->z[j] - 1];
      r[(i * n) + j] = constant(x);
      if (x <= D4_CN_CUTOFF) {
        double h = .5 * (1 + erf(((-D4_CN_EXP) * (x - u)) / u));
        cn[i] = plus(cn[i], constant(h));
        cn[j] = plus(cn[j], constant(h));
      }
    }
  }

  J e = constant(0);
  for (int pass = 0; pass < ((bx) ? (2) : (1)); pass++) {
    if (pass)
      for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++)
          for (int k = 0; k < j; k++) {
            int ids[3] = {(i * n) + j, (i * n) + k, (j * n) + k};
            double h =
                D4_S9 * (times(times(b[ids[0]], b[ids[1]]), b[ids[2]])).r;
            if (!h)
              continue;
            for (int l = 0; l < 3; l++) {
              int u = ids[l];
              int v = ids[(l + 1) % 3];
              int w = ids[(l + 2) % 3];
              double d = (r[u]).r;
              double x = d * d;
              double y = (times(r[v], r[v])).r;
              double z = (times(r[w], r[w])).r;
              double a = (x + y) - z;
              double c = (x + z) - y;
              double f = (y + z) - x;
              double t = 3 / (((8 * x) * y) * z);
              bb[u] = plus(
                  bb[u], constant((h * (1 + (((t * a) * c) * f))) / (b[u]).r));
              br[u] = plus(br[u], constant((((h * 2) * d) * t) *
                                           ((((c * f) + (a * f)) - (a * c)) -
                                            (((a * c) * f) / x))));
            }
          }

    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++) {
        int u = (i * n) + j;
        double x = (r[u]).r;
        if (x > D4_CUTOFF)
          continue;
        int a = g->z[i] - 1;
        int c = g->z[j] - 1;
        double p[23];
        double dp[23];
        double l[23];
        double dl[23];
        double k = 0;
        double ki = 0;
        double kj = 0;
        d4mix(a, c, (cn[i]).r, p, dp);
        d4mix(c, a, (cn[j]).r, l, dl);
        for (int f = 0; f < 23; f++) {
          k += p[f] * l[f];
          ki += dp[f] * l[f];
          kj += p[f] * dl[f];
        }

        k *= D4_S6; ki *= D4_S6; kj *= D4_S6;
        double t = (-D4_STEEPNESS) * (x - (D4_A1 * sqrt((3 * rr[a]) * rr[c])));
        double d = x + ((D4_A2 * .5) * (1 + erf(t)));
        double den = pow(d, 6);
        double v = k / den;
        if (!pass) {
          e = minus(e, times(constant(v), mulD(s[i], s[j])));
          va[i] = minus(va[i], times(constant(v), mulD(ds[i], s[j])));
          va[j] = minus(va[j], times(constant(v), mulD(ds[j], s[i])));
          if (x <= D4_ATM_CUTOFF)
            b[u] = constant(
                sqrt(fabs((times(times(constant(v), s0[i]), s0[j])).r)));
        } else {
          J bv = plus(
              minus(constant(0), mulD(s[i], s[j])),
              (v ? over(times(bb[u], b[u]), constant(2 * v)) : constant(0)));
          bc[i] = plus(bc[i], over(times(bv, constant(ki)), constant(den)));
          bc[j] = plus(bc[j], over(times(bv, constant(kj)), constant(den)));
          br[u] = minus(
              br[u],
              times(
                  over(times(times(bv, constant(6)), constant(v)), constant(d)),
                  constant(1 - (((D4_A2 * D4_STEEPNESS) * exp((-t) * t)) /
                                sqrt(PI)))));
        }
      }
  }

  if (bx)
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++) {
        double x = (r[(i * n) + j]).r;
        double u = rc[g->z[i] - 1] + rc[g->z[j] - 1];
        double t = (D4_CN_EXP * (x - u)) / u;
        radial(g, i, j,
               minus(br[(i * n) + j],
                     (x <= D4_CN_CUTOFF ? times(over(over(times(plus(bc[i], bc[j]),
                                                      constant(D4_CN_EXP)),
                                                constant(u)),
                                           constant(sqrt(PI))),
                                      constant(exp((-t) * t)))
                              : constant(0))));
      }

  free(buf);
  return (e).r;
}
