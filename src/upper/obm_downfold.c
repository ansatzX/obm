#include "obm.h"
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
extern void dgesvd_(char *, char *, int *, int *, double *, int *, double *,
                    double *, int *, double *, int *, double *, int *, int *);
int obm_pair(int n, int o, const double *X, int nt, const double *target, int k,
             int *ids, double *U) {
  if (o < 3 || n - o < 3 || k < 0 || k > 3)
    return -1;
  double score[n], w[n][3];
  int used[n];
  memset(used, 0, sizeof used);
  memset(U, 0, n * 6 * sizeof(double));
  for (int i = 0; i < n; i++) {
    score[i] = 0;
    for (int a = 0; a < nt; a++) {
      double x = 0;
      for (int j = 0; j < n; j++)
        x += target[a * n + j] * X[j * n + i];
      score[i] += x * x;
    }
  }
  for (int t = 0; t < 6; t++) {
    int best = -1;
    for (int i = t < 3 ? o - 1 : o; i >= 0 && i < n; i += t < 3 ? -1 : 1)
      if (!used[i] && (best < 0 || (t % 3 < k && score[i] > score[best])))
        best = i;
    ids[t] = best;
    used[best] = 1;
  }
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < i; j++)
      if (ids[i] < ids[j]) {
        int t = ids[i];
        ids[i] = ids[j];
        ids[j] = t;
      }
  for (int i = 0; i < 3; i++) {
    U[ids[i] * 6 + i] = 1;
    for (int j = 0; j < n; j++)
      w[j][i] = X[j * n + ids[i]];
  }
  double a[9] = {0}, u[9], v[9], d[3], work[128];
  int m = 3, l = 128, info;
  for (int t = 0; t < 3; t++) {
    int p = 0;
    double mx = 0;
    for (int j = 0; j < n; j++) {
      double s = 0;
      for (int i = 0; i < 3; i++)
        s += w[j][i] * w[j][i];
      if (s > mx) {
        p = j;
        mx = s;
      }
    }
    if (mx < 1e-18)
      return -2;
    double q[3];
    for (int i = 0; i < 3; i++) {
      q[i] = w[p][i] / sqrt(mx);
      for (int j = 0; j < 3; j++)
        a[3 * j + i] += X[p * n + ids[i + 3]] * X[p * n + ids[j]];
    }
    for (int j = 0; j < n; j++) {
      double z = 0;
      for (int i = 0; i < 3; i++)
        z += w[j][i] * q[i];
      for (int i = 0; i < 3; i++)
        w[j][i] -= z * q[i];
    }
  }
  dgesvd_("A", "A", &m, &m, a, &m, d, u, &m, v, &m, work, &l, &info);
  if (info)
    return -3;
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++) {
      double z = 0;
      for (int h = 0; h < 3; h++)
        z += u[3 * h + i] * v[3 * j + h];
      U[6 * ids[i + 3] + j + 3] = d[2] > 1e-10 ? z : i == j;
    }
  return 0;
}
int obm_gamma(int na, const double *r, const double *g, int coord, double *G,
              double *dG) {
  for (int a = 0; a < na; a++)
    for (int b = 0; b < na; b++) {
      double x = 2 / (g[a] + g[b]), s = x * x;
      for (int j = 0; j < 3; j++) {
        x = r[3 * a + j] - r[3 * b + j];
        s += x * x;
      }
      double y = a == b ? 0 : 1 / sqrt(s);
      G[a * na + b] = y;
      if (dG)
        dG[a * na + b] =
            coord < 0 ? 0
                      : -y * y * y * ((a == coord / 3) - (b == coord / 3)) *
                            (r[3 * a + coord % 3] - r[3 * b + coord % 3]);
    }
  return 0;
}
/* A pair (value,tangent) held in the two components of a C complex.
   Dual multiplication drops the tangent-tangent term exactly. */
typedef double complex dual;
static inline dual mul(dual a, dual b) {
  return CMPLX(creal(a) * creal(b), creal(a) * cimag(b) + cimag(a) * creal(b));
}
#define pack(x, y, i) CMPLX((x)[i], (y) ? (y)[i] : 0.)
#define dep(z) cimag(z)
#define SIX(i) for (int i = 0; i < 6; i++)
int obm_down(int n, int na, const int *off, const double *V, const double *G,
             const double *dG, const double *X, const double *dx,
             const double *U, const double *eps, const double *occ, int o,
             double ref, double ax, double *out, double *der, double *jout,
             double *kout) {
  if (n < 6 || n > 4096 || off[0] || off[na] != n || o < 3 || o > n - 3)
    return -1;
  int m = n * n;
  dual *D = calloc(3 * m + 12 * n + 72 * na, sizeof(dual));
  if (!D)
    return -2;
  dual *J = D + m, *K = J + m, *A = K + m, *W = A + 6 * n, *Q = W + 6 * n,
       *R = Q + 36 * na;
  dual H[1333] = {0}, ec = 0;
  for (int t = 0; t < n; t++) {
    double p = occ[t];
    if (t < o) {
      p -= 2;
      SIX(i) p += 2 * U[6 * t + i] * U[6 * t + i];
    }
    ec -= p * eps[t];
    SIX(i) SIX(j) H[6 * i + j] += U[6 * t + i] * U[6 * t + j] * eps[t];
    for (int i = 0; i < n; i++) {
      dual x = pack(X, dx, i * n + t);
      SIX(j) A[6 * i + j] += x * U[6 * t + j];
      if (p)
        for (int j = 0; j < n; j++)
          D[i * n + j] += mul(p * x, pack(X, dx, j * n + t));
    }
  }
  for (int a = 0; a < na; a++) {
    int f = off[a], z = off[a + 1] - f;
    if (z < 1 || z > 16) {
      free(D);
      return -3;
    }
    for (int i = f; i < f + z; i++)
      SIX(p) SIX(q) Q[36 * a + 6 * p + q] += mul(A[6 * i + p], A[6 * i + q]);
    for (int b = 0; b < na; b++)
      if (b != a) {
        dual g = pack(G, dG, a * na + b);
        for (int i = f; i < f + z; i++)
          for (int j = off[b]; j < off[b + 1]; j++) {
            J[i * n + i] += mul(g, D[j * n + j]);
            K[i * n + j] = mul(g, D[i * n + j]);
          }
      }
    /* Pair-density transform at one center only. */
    dual L[z * z][36], M[z * z][36];
    memset(M, 0, sizeof M);
    for (int i = 0; i < z * z; i++)
      SIX(p)
    SIX(q)
    L[i][6 * p + q] = mul(A[6 * (f + i / z) + p], A[6 * (f + i % z) + q]);
    for (int i = 0; i < z * z; i++)
      for (int j = 0; j < z * z; j++) {
        double v = *V++;
        if (!v)
          continue;
        J[(f + i / z) * n + f + i % z] += v * D[(f + j / z) * n + f + j % z];
        K[(f + i / z) * n + f + j / z] += v * D[(f + i % z) * n + f + j % z];
        for (int t = 0; t < 36; t++)
          M[i][t] += v * L[j][t];
      }
    for (int i = 0; i < z * z; i++)
      for (int t = 0; t < 36; t++)
        for (int u = 0; u < 36; u++)
          H[36 + t * 36 + u] += mul(L[i][t], M[i][u]);
  }
  for (int a = 0; a < na; a++)
    for (int b = 0; b < na; b++)
      for (int t = 0; t < 36; t++)
        R[a * 36 + t] += mul(pack(G, dG, a * na + b), Q[b * 36 + t]);
  for (int a = 0; a < na; a++)
    for (int t = 0; t < 36; t++)
      for (int u = 0; u < 36; u++)
        H[36 + t * 36 + u] += mul(Q[a * 36 + t], R[a * 36 + u]);
  for (int i = 0; i < m; i++) {
    if (jout)
      jout[i] = creal(J[i]);
    if (kout)
      kout[i] = creal(K[i]);
    ec += mul(D[i], (.5 * ax * J[i] - (.5 * ax - .25) * K[i]));
    dual h = -.5 * (1 + ax) * J[i] + .5 * ax * K[i];
    SIX(p) W[6 * (i / n) + p] += mul(h, A[6 * (i % n) + p]);
  }
  for (int i = 0; i < n; i++)
    SIX(p) SIX(q) H[p * 6 + q] += mul(A[i * 6 + p], W[i * 6 + q]);
  H[1332] = ref + ec;
  for (int i = 0; i < 1333; i++) {
    out[i] = creal(H[i]);
    if (der)
      der[i] = dep(H[i]);
  }
  free(D);
  return 0;
}
int obm_contract(const double *d, const double *rdm, double *y) {
  double s = d[1332] * rdm[1332];
  for (int i = 0; i < 1332; i++)
    s += (i < 36 ? 1 : .5) * d[i] * rdm[i];
  *y = s;
  return 0;
}
