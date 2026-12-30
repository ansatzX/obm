// SPDX-License-Identifier: LGPL-3.0-or-later
#include "blas.h"
#include "gx.h"
#include "libgxtb.h"
#include "response.h"
static _Thread_local double *etf;
void gx_etf_output(double *out) { etf = out; }
extern int gx_pull(const G *, double, const double *, double, const double *,
                   const double *, const double *, const double *,
                   const double *, double *);
extern void gx_block(const double *);
extern int zsolve(const G *, double, const double *, const double *,
                  const double *, const double *, const double *,
                  const double *, double *, double *, double *);
int gx_pullback_block(int32_t n, const int32_t *z, const double *x,
                      double charge, double temp, const double *S,
                      const double *D, const double *Q, const double *H,
                      const double *q, const double *cn, const double *C,
                      const double *e, const double *occ, double w,
                      const double *bS, const double *bC, const double *be,
                      const double *bn, const double *gamma,
                      const double *blocks, double *grad, double *stats) {
  int d[3];
  if (gx_size(n, z, d) || !x || !S || !D || !Q || !H || !q || !cn || !C || !e ||
      !occ || !grad || !stats)
    return -1;
  int s = d[0], m = d[1], rc = -2;
  size_t l = (size_t)m * m;
  int *a = calloc(3 * s + 1 + m, sizeof(int));
  double *p = calloc(7 * l + 19 * s + n, sizeof(double));
  if (!a || !p)
    goto end;
  double *f = p + l, *v = f + l, *work = v + l, *mat = work + l, *u = mat + l,
         *ket = u + l, *co = ket + l;
  G g = {n,
         m,
         s,
         z,
         x,
         a,
         a + s,
         a + 2 * s,
         a + 3 * s + 1,
         (double *)q,
         (double *)cn,
         co + 18 * s,
         co,
         co + 9 * s,
         (double *)S,
         (double *)D,
         (double *)Q,
         (double *)H};
  for (int i = 0, j = 0, k = 0; i < n; i++)
    for (int t = 0; t < elem[z[i]].ns; t++, j++) {
      g.atom[j] = i;
      g.loc[j] = t;
      g.ao[j] = k;
      for (int h = 0; h < 2 * elem[z[i]].sh[t].l + 1; h++)
        g.shell[k++] = j;
    }
  g.ao[s] = m;
  for (int i = 0; i < 4; i++)
    stats[i] = 0;
  if (gamma) {
    mmul(m, 0, 0, C, gamma, u, 0);
    mmul(m, 0, 1, u, C, ket, 0);
    mmul(m, 0, 0, S, u, mat, 0);
    if (bC)
      for (size_t i = 0; i < l; i++)
        mat[i] += bC[i];
    bC = mat;
  }
  if (bC || be || bn) {
    gx_block(blocks);
    rc = zsolve(&g, temp, C, e, occ, bC, be, bn, f, v, stats);
    gx_block(NULL);
    if (rc)
      goto end;
  }
  for (size_t i = 0; i < l; i++)
    work[i] = C[i] * occ[i % m];
  mmul(m, 0, 1, work, C, p, 0);
  for (size_t i = 0; i < l; i++)
    work[i] *= e[i % m];
  mmul(m, 0, 1, work, C, u, 0);
  for (size_t i = 0; i < l; i++)
    v[i] += (bS ? bS[i] : 0) - w * u[i];
  rc = gx_pull(&g, charge, p, w, f, v, NULL, NULL, gamma ? ket : NULL, grad);
  if (!rc && gamma && etf) {
    for (size_t i = 0; i < l; i++)
      v[i] += .5 * ket[i];
    rc = gx_pull(&g, charge, p, w, f, v, NULL, NULL, NULL, etf);
  }
end:
  release_response();
  etf = NULL;
  free(a);
  free(p);
  return rc;
}
int gx_pullback(int32_t n, const int32_t *z, const double *x, double charge,
                double temp, const double *S, const double *D, const double *Q,
                const double *H, const double *q, const double *cn,
                const double *C, const double *e, const double *occ, double w,
                const double *bS, const double *bC, const double *be,
                const double *bn, const double *gamma, double *grad,
                double *stats) {
  return gx_pullback_block(n, z, x, charge, temp, S, D, Q, H, q, cn, C, e, occ,
                           w, bS, bC, be, bn, gamma, NULL, grad, stats);
}
extern int gx_four(const G *g, double temp, const double *C, const double *e,
                   const double *n, const double *bc, const double *be,
                   const double *bn, const double *transport,
                   const double *blocks, double *bf, double *bs, double *stats);
extern void gx_batch_thermal(int);
extern int gx_many(G *, double, const double *, const double *, double *,
                   double *, double *, double *);
static _Thread_local double audit_translation[9];
void gx_translation(double *out) {
  memcpy(out, audit_translation, sizeof audit_translation);
}
int gx_response(int n, const int *z, const double *x, double charge,
                double temp, const double *S, const double *D, const double *Q,
                const double *H, const double *q, const double *cn,
                const double *C, const double *e, const double *occ,
                const double *w, const double *bS, const double *bC,
                const double *be, const double *bn, const double *gamma,
                const double *blocks, const double *direct, double gap,
                double *out, double *stats) {
  int dims[3];
  if (gx_size(n, z, dims) || !(gap > 0) || !out || !stats || !w || !gamma ||
      !direct || !x || !S || !D || !Q || !H || !q || !cn || !C || !e || !occ ||
      !bC || !bS || !be || !bn)
    return -1;
  int s = dims[0], m = dims[1], l = m * m, rc = -2;
  int *a = calloc(3 * s + 1 + m, sizeof(int));
  double *p = calloc(13 * l + 19 * s + n, sizeof(double));
  if (!a || !p)
    goto end;
  double *f = p + l, *v = f + 4 * l, *work = v + 4 * l, *mat = work + l,
         *u = mat + l, *ket = u + l, *co = ket + l;
  G g = {n,
         m,
         s,
         z,
         x,
         a,
         a + s,
         a + 2 * s,
         a + 3 * s + 1,
         (double *)q,
         (double *)cn,
         co + 18 * s,
         co,
         co + 9 * s,
         (double *)S,
         (double *)D,
         (double *)Q,
         (double *)H};
  for (int i = 0, j = 0, k = 0; i < n; i++)
    for (int t = 0; t < elem[z[i]].ns; t++, j++) {
      g.atom[j] = i;
      g.loc[j] = t;
      g.ao[j] = k;
      for (int h = 0; h < 2 * elem[z[i]].sh[t].l + 1; h++)
        g.shell[k++] = j;
    }
  g.ao[s] = m;
  mmul(m, 0, 0, C, gamma, u, 0);
  mmul(m, 0, 1, u, C, ket, 0);
  mmul(m, 0, 0, S, u, mat, 0);
  gx_batch_thermal(m);
  memset(stats, 0, 16 * sizeof(double));
  extern _Thread_local int gx_geometry;
  if(gx_geometry) {
    memset(ket,0,sizeof(double)*l);
    memset(mat,0,sizeof(double)*l);
  }
  rc = gx_geometry ? 5 : gx_four(&g, temp, C, e, occ, bC, be, bn, mat, blocks, f, v, stats);
  if (rc == 5 || rc == 6) {
    int indef = rc == 6;
    if (indef)
      gx_solver_mode(1);
    memset(stats, 0, 16 * sizeof(double));
    for (int h = 0; h < (gx_geometry ? 3 : 4); h++) {
      gx_block(blocks && h < 3 ? blocks + h * l : NULL);
      rc = zsolve(&g, temp, C, e, occ, h < 3 ? bC + h * l : mat,
                  h < 3 ? be + h * m : NULL, h < 3 ? bn + h * m : NULL,
                  f + h * l, v + h * l, stats + 4 * h);
      gx_block(NULL);
      if (rc)
        break;
    }
    if (indef)
      gx_solver_mode(0);
  }
  if (rc)
    goto end;
  for (int i = 0; i < l; i++)
    work[i] = C[i] * occ[i % m];
  mmul(m, 0, 1, work, C, p, 0);
  for (int i = 0; i < l; i++)
    work[i] *= e[i % m];
  mmul(m, 0, 1, work, C, u, 0);
  for (int h = 0; h < 3; h++)
    for (int i = 0; i < l; i++)
      v[h * l + i] += bS[h * l + i] - w[h] * u[i];
  rc = gx_many(&g, charge, p, w, f, v, ket, out);
  if (!rc)
    for (int k = 0; k < 3; k++) {
      long double sum = 0, raw = 0, motion = 0;
      for (int a0 = 0; a0 < n; a0++) {
        int i = 3 * a0 + k;
        for (int h = 0; h < 3; h++)
          out[3 * n * h + i] += direct[3 * n * h + i];
        double h = out[6 * n + i], mo = out[9 * n + i];
        sum += h;
        motion += mo;
        raw += mo + h / gap;
        out[12 * n + i] += mo + h / gap;
      }
      /* Equal weights for all nuclei. Keep the lab-frame result independent.
         The final cast to double may lose absolute precision at tiny gaps. */
      long double projected = 0;
      for (int a0 = 0; a0 < n; a0++) {
        int i = 3 * a0 + k;
        long double h = out[6 * n + i] - sum / n;
        double etf = (double)(h / gap + (out[9 * n + i] - motion / n));
        out[9 * n + i] = etf;
        projected += etf;
      }
      audit_translation[k] = sum;
      audit_translation[k + 3] = raw;
      audit_translation[k + 6] = projected;
    }
end:
  gx_solution(NULL);
  gx_batch_thermal(0);
  release_response();
  free(a);
  free(p);
  return rc;
}
