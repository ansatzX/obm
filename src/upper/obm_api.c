#include "obm.h"
#include <math.h>
#include <stdlib.h>
/* Either select U at the central point, or reuse an existing frozen U.
   coord < 0 skips differentiation. P is the immutable singlet projector. */
int obm_eval(int na, const int *Z, const double *r, const double *g, int ns,
             const int *atom, const int *l, const int *np, const int *off,
             const double *ex, const double *co, int n, double ref,
             const double *C, const double *eps, const double *occ,
             const double *V, int nt, const double *target, int k, double ax,
             int select, int coord, int *ids, double *U, double *h, double *dh,
             const double *P, double *E, double *c) {
  if (n < 6 || n > 4096 || na < 1 || na > n || ns < na || ns > n ||
      coord >= 3 * na || (coord >= 0 && !dh) || nt < 0 || !isfinite(ref))
    return -1;
  int f[na + 1], aos[n], u = 0, m = n * n, b = na * na, rc = 0;
  for (int i = 0; i < ns; i++) {
    if (atom[i] < 0 || atom[i] >= na || l[i] < 0 || l[i] > 3 ||
        (i && atom[i] < atom[i - 1]) || u + 2 * l[i] + 1 > n)
      return -2;
    for (int j = 0; j < 2 * l[i] + 1; j++)
      aos[u++] = atom[i];
  }
  if (u != n)
    return -3;
  f[0] = 0;
  for (int i = 0; i < na; i++) {
    u = f[i];
    while (u < n && aos[u] == i)
      u++;
    if (u <= f[i] || u - f[i] > 16 || !(g[i] > 0))
      return -4;
    f[i + 1] = u;
  }
  double ne = 0;
  for (int i = 0; i < n; i++)
    ne += occ[i];
  if (!isfinite(ne) || ne < 5.9999 || ne > 2 * n - 5.9999 ||
      fabs(ne - 2 * round(ne / 2)) > 1e-4)
    return -5;
  int o = (int)round(ne / 2);
  double *S = calloc((coord >= 0 ? 9 : 3) * m + 2 * b, sizeof(double));
  if (!S)
    return -6;
  double *B = S + m, *X = B + m, *G = X + m, *dg = G + b,
         *ds = coord >= 0 ? dg + b : NULL, *d = ds ? ds + 3 * m : NULL,
         *db = d ? d + m : NULL, *dx = db ? db + m : NULL;
  rc = obm_s(na, Z, r, ns, atom, l, np, off, ex, co, n, S, ds);
  if (rc)
    goto done;
  if (ds)
    for (int i = 0; i < m; i++)
      d[i] = ds[coord % 3 * m + i] *
             ((aos[i / n] == coord / 3) - (aos[i % n] == coord / 3));
  rc = obm_ortho(n, na, f, NULL, S, d, B, db);
  if (rc)
    goto done;
  rc = obm_map(n, B, db, S, d, C, X, dx);
  if (rc)
    goto done;
  if (select) {
    rc = obm_pair(n, o, X, nt, target, k, ids, U);
    if (rc)
      goto done;
  }
  rc = obm_gamma(na, r, g, coord, G, dg);
  if (rc)
    goto done;
  rc = obm_down(n, na, f, V, G, dg, X, dx, U, eps, occ, o, ref, ax, h, dh, NULL,
                NULL);
  if (!rc && P)
    rc = obm_ci(P, h, E, c);
done:
  free(S);
  return rc;
}
#include <cblas.h>
int obm_prepare(int n, const double *S, double *C) {
  if (n < 1 || n > 4096)
    return -1;
  double *A = calloc(2 * n * n, sizeof(double));
  if (!A)
    return -2;
  double *B = A + n * n;
  cblas_dgemm(101, 111, 111, n, n, n, 1, S, n, C, n, 0, A, n);
  cblas_dgemm(101, 112, 111, n, n, n, 1, C, n, A, n, 0, B, n);
  double err = 0;
  for (int i = 0; i < n; i++) {
    double t = 0;
    for (int j = 0; j < n; j++)
      t += fabs(B[i * n + j] - (i == j));
    if (!isfinite(t) || t > 1.e-6) {
      free(A);
      return -3;
    }
    err = fmax(t, err);
  }
  int rc = 0;
  if (err > 1.e-10) {
    rc = obm_low(n, B, NULL, A, NULL);
    if (!rc) {
      cblas_dgemm(101, 111, 111, n, n, n, 1, C, n, A, n, 0, B, n);
      for (int i = 0; i < n * n; i++)
        C[i] = B[i];
    }
  }
  free(A);
  return rc;
}
