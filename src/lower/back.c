// SPDX-License-Identifier: LGPL-3.0-or-later
#include "blas.h"
#include "gx.h"
extern int basis_pair(G *, double, const double *, const double *,
                      const double *, double *);
extern int integral_bar(G *, double *, double *, double *, double *);
extern int fixed_bar(const G *, const double *, const double *, double,
                     double *, double *, double *);
extern void gx_ket(const G *, const double *, double *, double *);
int gx_pull(const G *g, double charge, const double *P, double weight,
            const double *bF, const double *bS, const double *bco,
            const double *bq, const double *ket, double *grad) {
  int n = g->n, m = g->m, s = g->s, rc = 1;
  size_t mm = (size_t)m * m;

  double *bar = calloc(11 * mm + 4 * n + 36 * s, sizeof(double));
  if (!bar)
    return 1;
  double *bc = bar + 11 * mm, *cn = bc + 18 * s;
  G a = *g;
  a.q = cn + n;
  a.cn = a.q + n;
  a.bc = a.cn + n;
  a.co = a.bc + n;
  a.hc = a.co + 9 * s;
  memset(grad, 0, 3 * n * sizeof(double));
  if (basis(&a, charge))
    goto end;
  if (bS)
    memcpy(bar, bS, mm * sizeof(double));
  if (bco)
    for (int i = 0, k = 0; i < s; i++)
      for (int j = 0; j < SHELL(g, i).ng; j++)
        bc[i * 9 + j] = bco[k++];
  if (ket)
    gx_ket(&a, ket, grad, bc);
  if (fixed_bar(&a, P, bF, weight, bar, cn, grad) ||
      integral_bar(&a, bar, cn, bc, grad) ||
      basis_pair(&a, charge, bc, cn, bq, grad))
    goto end;
  for (int i = 0; i < 3 * n; i++)
    if (!isfinite(grad[i]))
      goto end;
  rc = 0;
end:
  free(bar);
  return rc;
}
int gx_deriv(const G *g, double charge, const double *C, const double *eps,
             const double *occ, double *grad) {
  int m = g->m;
  size_t l = (size_t)m * m;
  double *p = calloc(3 * l, sizeof(double));
  if (!p)
    return 1;
  double *w = p + l, *b = w + l;
  for (int i = 0; i < m * m; i++)
    b[i] = C[i] * occ[i % m];
  mmul(m, 0, 1, b, C, p, 0);
  for (int i = 0; i < m * m; i++)
    b[i] *= -eps[i % m];
  mmul(m, 0, 1, b, C, w, 0);
  int rc = gx_pull(g, charge, p, 1, NULL, w, NULL, NULL, NULL, grad);
  free(p);
  return rc;
}
extern int many_integrals(G *, int, double **, double **, double **, double **);
/* Three Hamiltonian contractions and the MO connection. The fourth
   channel uses symmetric ket transport. Its antisymmetric part is
   contracted separately so neither NAC needs another CP solve. */
extern int fixed_four(const G*,const double*,const double*,const double*,double**,double**,double**);
int gx_many(G *g, double charge, const double *p, const double *w, double *f,
            double *v, double *ket, double *out) {
  int n = g->n, s = g->s, l = g->m * g->m, stride = 11 * l + 18 * s + n, rc = 1;
  double *buf = calloc(4 * stride + 5 * n + 36 * s, sizeof(double));
  if (!buf)
    return 1;
  double *bar[4], *bc[4], *cn[4], *grad[4];
  G a = *g;
  a.q = buf + 4 * stride;
  a.cn = a.q + n;
  a.bc = a.cn + n;
  a.co = a.bc + n;
  a.hc = a.co + 9 * s;
  if (basis(&a, charge))
    goto end;
  memset(out, 0, 15 * n * sizeof(double));
  for (int h = 0; h < 4; h++) {
    bar[h] = buf + h * stride;
    bc[h] = bar[h] + 11 * l;
    cn[h] = bc[h] + 18 * s;
    grad[h] = out + 3 * n * h;
    memcpy(bar[h], v + h * l, l * sizeof(double));
  }
  if (fixed_four(&a,p,f,w,bar,cn,grad)) goto end;
  for (int i = 0; i < l; i++)
    /* ket contribution */
    bar[3][i] += .5 * ket[i];
  if (many_integrals(&a, 4, bar, cn, bc, grad))
    goto end;
  for (int h = 0; h < 4; h++)
    if (basis_pair(&a, charge, bc[h], cn[h], NULL, grad[h]))
      goto end;
  double *acc = a.hc + 9 * s, *zero = acc + 18 * s;
  for (int i = 0; i < g->m; i++)
    for (int j = 0; j <= i; j++) {
      int u = i * g->m + j, t = j * g->m + i;
      double z = .5 * (ket[u] - ket[t]);
      ket[u] = z;
      ket[t] = -z;
    }
  gx_ket(&a, ket, out + 12 * n, acc);
  if (basis_pair(&a, charge, acc, zero, NULL, out + 12 * n))
    goto end;
  for (int i = 0; i < 15 * n; i++)
    if (!isfinite(out[i]))
      goto end;
  rc = 0;
end:
  free(buf);
  return rc;
}
