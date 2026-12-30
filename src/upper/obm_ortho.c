#include "obm.h"
#include <cblas.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
extern void dsyev_(char *, char *, int *, double *, int *, double *, double *,
                   int *, int *);
#define MAT(A, B, C, t, u, b)                                                  \
  cblas_dgemm(101, t, u, n, n, n, 1, A, n, B, n, b, C, n)
#define N 111
#define T 112
int obm_low(int n, const double *S, const double *d, double *B, double *db) {
  if (n < 1 || n > 4096 || (d && !db))
    return -1;
  int m = n * n, w = 68 * n, rc;
  double *v = calloc(3 * m + w + n, sizeof(double));
  if (!v)
    return -2;
  double *a = v + m, *b = a + m, *e = b + m, *work = e + n;
  memcpy(v, S, m * sizeof(double));
  dsyev_("V", "U", &n, v, &n, e, work, &w, &rc);
  if (rc || !(e[0] > 1e-11)) {
    free(v);
    return -3;
  }
  for (int i = 0; i < n; i++) {
    e[i] = sqrt(e[i]);
    for (int j = 0; j < n; j++)
      a[i * n + j] = v[i * n + j] / e[i];
  }
  MAT(v, a, B, T, N, 0);
  if (d) {
    MAT(v, d, a, N, N, 0);
    MAT(a, v, b, N, T, 0);
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        b[i * n + j] /= -e[i] * e[j] * (e[i] + e[j]);
    MAT(v, b, a, T, N, 0);
    MAT(a, v, db, N, N, 0);
  }
  free(v);
  return 0;
}
int obm_map(int n, const double *B, const double *dB, const double *S,
            const double *d, const double *C, double *X, double *dx) {
  double *a = calloc(n * n, sizeof(double));
  if (!a)
    return -2;
  MAT(B, S, a, T, N, 0);
  MAT(a, C, X, N, N, 0);
  if (d) {
    MAT(dB, S, a, T, N, 0);
    MAT(B, d, a, T, N, 1);
    MAT(a, C, dx, N, N, 0);
  }
  free(a);
  return 0;
}
/* A principal block is held first. Project its span out of all other columns
   before symmetric normalization of the residual metric. */
static int stage(int n, const int *mask, const double *S, const double *d,
                 double *B, double *db) {
  if (!mask)
    return obm_low(n, S, d, B, db);
  int m = n * n, rc;
  double *a = calloc(10 * m, sizeof(double));
  if (!a)
    return -2;
  double *b = a + m, *u = b + m, *v = u + m, *p = v + m, *q = p + m, *r = q + m,
         *s = r + m, *x = s + m, *y = x + m;
  for (int i = 0; i < m; i++)
    if (mask[i / n] && mask[i % n]) {
      a[i] = S[i];
      if (d)
        b[i] = d[i];
    } else
      a[i] = i / n == i % n;
  rc = obm_low(n, a, d ? b : NULL, u, v);
  if (rc)
    goto done;
  for (int i = 0; i < n; i++)
    if (!mask[i])
      u[i * n + i] = 0;
  MAT(u, u, a, N, N, 0);
  MAT(a, S, p, N, N, 0);
  if (d) {
    MAT(u, v, b, N, N, 0);
    MAT(v, u, b, N, N, 1);
    MAT(a, d, q, N, N, 0);
    MAT(b, S, q, N, N, 1);
  }
  for (int i = 0; i < m; i++) {
    p[i] = mask[i % n] ? u[i] : (i / n == i % n) - p[i];
    q[i] = mask[i % n] ? v[i] : -q[i];
  }
  MAT(S, p, a, N, N, 0);
  MAT(p, a, r, T, N, 0);
  if (d) {
    MAT(q, a, s, T, N, 0);
    MAT(S, q, b, N, N, 0);
    MAT(d, p, b, N, N, 1);
    MAT(p, b, s, T, N, 1);
  }
  rc = obm_low(n, r, d ? s : NULL, x, y);
  if (rc)
    goto done;
  MAT(p, x, B, N, N, 0);
  if (d) {
    MAT(p, y, db, N, N, 0);
    MAT(q, x, db, N, N, 1);
  }
done:
  free(a);
  return rc;
}
int obm_ortho(int n, int na, const int *off, const int *mask, const double *S,
              const double *d, double *B, double *db) {
  if (n < 1 || n > 4096 || off[0] || off[na] != n)
    return -1;
  int m = n * n, rc = 0;
  double *L = calloc(8 * m, sizeof(double));
  if (!L)
    return -2;
  double *D = L + m, *a = D + m, *b = a + m, *u = b + m, *v = u + m, *r = v + m,
         *s = r + m;
  for (int k = 0; k < na; k++) {
    int h = off[k], z = off[k + 1] - h;
    if (z <= 0 || off[k + 1] > n) {
      rc = -1;
      goto done;
    }
    for (int i = 0; i < z * z; i++) {
      int j = (h + i / z) * n + h + i % z;
      a[i] = S[j];
      if (d)
        b[i] = d[j];
    }
    rc = stage(z, mask ? mask + h : NULL, a, d ? b : NULL, u, v);
    if (rc)
      goto done;
    for (int i = 0; i < z * z; i++) {
      int j = (h + i / z) * n + h + i % z;
      L[j] = u[i];
      D[j] = v[i];
    }
  }
  MAT(S, L, a, N, N, 0);
  MAT(L, a, r, T, N, 0);
  if (d) {
    MAT(D, a, s, T, N, 0);
    MAT(S, D, b, N, N, 0);
    MAT(d, L, b, N, N, 1);
    MAT(L, b, s, T, N, 1);
  }
  rc = stage(n, mask, r, d ? s : NULL, u, v);
  if (rc)
    goto done;
  MAT(L, u, B, N, N, 0);
  if (d) {
    MAT(D, u, db, N, N, 0);
    MAT(L, v, db, N, N, 1);
  }
done:
  free(L);
  return rc;
}
