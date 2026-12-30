// SPDX-License-Identifier: LGPL-3.0-or-later
#include "blas.h"
#include "jac.h"
#include "d4_vjp.h"
static void jmul(int n, const Dual *a, const Dual *b, Dual *c) {
  size_t l = (size_t)n * n;
  double *u = calloc(6 * l, sizeof(double));
  if (!u) {
    for (size_t i = 0; i < l; i++)
      c[i] = NAN;
    return;
  }
  double *v = u + l, *du = v + l, *dv = du + l, *p = dv + l, *dp = p + l;
  for (size_t i = 0; i < l; i++) {
    u[i] = creal(a[i]);
    v[i] = creal(b[i]);
    du[i] = cimag(a[i]);
    dv[i] = cimag(b[i]);
  }
  mmul(n, 0, 0, u, v, p, 0);
  mmul(n, 0, 0, du, v, dp, 0);
  mmul(n, 0, 0, u, dv, dp, 1);
  for (size_t i = 0; i < l; i++)
    c[i] = p[i] + I * dp[i];
  free(u);
}
int kernel_dual(const G *g, const double *P, const double *dP, double *dF) {
  int n = g->n, m = g->m, s = g->s;
  size_t l = (size_t)m * m;
  Dual *b = calloc(6 * n + 18 * s + 13 * l, sizeof(Dual));
  if (!b)
    return 1;
  Dual *x = b, *q = x + 3 * n, *co = q + 3 * n, *S = co + 18 * s,
       *p = S + 11 * l, *f = p + l;
  Gdual a = {n,      m,          s,        g->z,  x,         g->atom,
             g->loc, g->ao,      g->shell, q,     q + n,     q + 2 * n,
             co,     co + 9 * s, S,        S + l, S + 4 * l, S + 10 * l};
  for (int i = 0; i < 3 * n; i++)
    x[i] = g->x[i];
  for (int i = 0; i < n; i++) {
    q[i] = g->q[i];
    q[i + n] = g->cn[i];
    q[i + 2 * n] = g->bc[i];
  }
  for (size_t i = 0; i < l; i++) {
    p[i] = P[i] + I * dP[i];
    S[i] = g->S[i];
    a.H[i] = g->H[i];
    for (int j = 0; j < 3; j++)
      a.D[j * l + i] = g->D[j * l + i];
    for (int j = 0; j < 6; j++)
      a.Q[j * l + i] = g->Q[j * l + i];
  }
  Dual E = gx_fixeddual(&a, p, f, NULL);
  for (size_t i = 0; i < l; i++)
    dF[i] = cimag(f[i]);
  free(b);
  return !isfinite(creal(E));
}
static double reduce(Dual a, double w) { return w * creal(a) + cimag(a); }
int fixed_bar(const G *g, const double *P, const double *dP, double w,
              double *bar, double *cnbar, double *grad) {
  int m = g->m, n = g->n, s = g->s, l = m * m;
  Dual *buf = calloc(14 * l + 28 * n + 2 * s, sizeof(Dual));
  if (!buf)
    return 1;
  Dual *x = buf, *cn = x + 3 * n, *S = cn + n, *p = S + 11 * l, *f = p + l;
  Gdual a = {n,      m,     s,        g->z,  x,         g->atom,
             g->loc, g->ao, g->shell, NULL,  cn,        NULL,
             NULL,   NULL,  S,        S + l, S + 4 * l, S + 10 * l};
  for (int i = 0; i < 3 * n; i++)
    x[i] = g->x[i];
  for (int i = 0; i < n; i++)
    cn[i] = g->cn[i];
  for (int i = 0; i < 11 * l; i++)
    S[i] = i < l        ? g->S[i]
           : i < 4 * l  ? g->D[i - l]
           : i < 10 * l ? g->Q[i - 4 * l]
                        : g->H[i - 10 * l];
  for (int i = 0; i < l; i++)
    p[i] = P[i] + I * (dP ? dP[i] : 0);
  bx = f + l;
  bcn = bx + 3 * n;
  bs = bcn + n;
  Dual *q = bs + l, *qa = q + s, *d = qa + n, *t = d + 3 * n, *v = t + 6 * n,
       *va = v + s, *vd = va + n, *vt = vd + 3 * n;
  GxEval ev;
  int err = gx_analyze(&a, p, q, qa, d, t) ||
            gx_eval_state(&a, p, q, qa, d, t, f, &ev, v, va, vd, vt);
  if (!err) {
    for (int i = 0; i < 3 * n; i++)
      grad[i] += reduce(bx[i], w);
    for (int i = 0; i < n; i++)
      cnbar[i] += reduce(bcn[i], w);
    for (int i = 0; i < l; i++) {
      int sh = g->shell[i / m], k = g->atom[sh];
      bar[i] += reduce(bs[i] - mulD(p[i], v[sh] + va[k]), w);
      for (int j = 0; j < 3; j++)
        bar[(j + 1) * l + i] -= reduce(mulD(p[i], vd[3 * k + j]), w);
      for (int j = 0; j < 6; j++)
        bar[(j + 4) * l + i] -= reduce(mulD(p[i], vt[6 * k + j]), w);
      bar[10 * l + i] = reduce(p[i], w);
    }
  }
  bx = bcn = bs = NULL;
  free(buf);
  return err;
}
