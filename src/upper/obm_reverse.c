#include "obm.h"
#include <cblas.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define mm(t, u, m, n, k, a, A, B, b, C)                                       \
  cblas_dgemm(101, t, u, m, n, k, a, A, (t == 111 ? (k) : (m)), B,             \
              (u == 111 ? (n) : (k)), b, C, n)
#define NN 111
#define TR 112
extern void dsyevd_(char *, char *, int *, double *, int *, double *, double *,
                    int *, int *, int *, int *);
static int spectrum(int n, const double *S, double *V, double *w,
                    double *work) {
  int l = 2 * n * n + 6 * n + 1, li = 5 * n + 3, iw[li], rc;
  memcpy(V, S, n * n * sizeof(double));
  dsyevd_("V", "U", &n, V, &n, w, work, &l, iw, &li, &rc);
  if (rc || !(w[0] > 1.e-11))
    return -1;
  for (int i = 0; i < n; i++)
    w[i] = sqrt(w[i]);
  return 0;
}
/* Build a J+b K; D symmetric. */
static void jk(int n, int na, const int *f, const double *V, const double *G,
               const double *D, double a, double b, double *out) {
  double tr[na];
  for (int u = 0; u < na; u++) {
    tr[u] = 0;
    for (int i = f[u]; i < f[u + 1]; i++)
      tr[u] += D[i * n + i];
  }
  for (int u = 0; u < na; u++) {
    int lo = f[u], z = f[u + 1] - lo;
    double j = 0;
    for (int v = 0; v < na; v++) {
      double g = G[u * na + v];
      j += g * tr[v];
      for (int i = lo; i < lo + z; i++)
        for (int l = f[v]; l < f[v + 1]; l++)
          out[i * n + l] = b * g * D[i * n + l];
    }
    for (int i = lo; i < lo + z; i++)
      out[i * n + i] += a * j;
    for (int i = lo; i < lo + z; i++)
      for (int j = lo; j < lo + z; j++)
        for (int k = lo; k < lo + z; k++)
          for (int l = lo; l < lo + z; l++) {
            double x = *V++;
            if (x) {
              out[i * n + j] += a * x * D[k * n + l];
              out[i * n + k] += b * x * D[j * n + l];
            }
          }
  }
}
/* M[ij,pq] is the action of the local Coulomb tensor on active pairs.
   Inter-center terms occupy only diagonal AO pairs. */
static void pairs(int na, const int *f, const double *V, const double *G,
                  const double *A, double *Q, double *L, double *M,
                  double *h2) {
  int t = 0;
  for (int u = 0; u < na; u++) {
    for (int i = f[u]; i < f[u + 1]; i++)
      for (int j = f[u]; j < f[u + 1]; j++, t++)
        for (int p = 0; p < 6; p++)
          for (int q = 0; q < 6; q++) {
            double x = A[i * 6 + p] * A[j * 6 + q];
            L[t * 36 + p * 6 + q] = x;
            if (i == j)
              Q[u * 36 + p * 6 + q] += x;
          }
  }
  double R[na * 36];
  mm(NN, NN, na, 36, na, 1, G, Q, 0, R);
  t = 0;
  for (int u = 0; u < na; u++) {
    int z = f[u + 1] - f[u], m = z * z;
    mm(NN, NN, m, 36, m, 1, V, L + 36 * t, 0, M + 36 * t);
    for (int i = 0; i < m; i += z + 1)
      for (int p = 0; p < 36; p++)
        M[(t + i) * 36 + p] += R[u * 36 + p];
    V += m * m;
    t += m;
  }
  mm(TR, NN, 36, 36, t, 1, L, M, 0, h2);
}
static void direct(int n, int na, const int *f, const double *r,
                   const double *G, const double *D, const double *T,
                   const double *Q, const double *d2, double a, double b,
                   double d, double e, double *out) {
  double tr[na], tt[na], Y[na * 36];
  mm(NN, NN, na, 36, 36, 1, Q, d2, 0, Y);
  memset(out, 0, 3 * na * sizeof(double));
  for (int u = 0; u < na; u++) {
    tr[u] = tt[u] = 0;
    for (int i = f[u]; i < f[u + 1]; i++) {
      tr[u] += D[i * n + i];
      tt[u] += T[i * n + i];
    }
  }
  for (int u = 0; u < na; u++)
    for (int v = 0; v < u; v++) {
      double w = a * (tt[u] * tr[v] + tt[v] * tr[u]) + 2 * d * tr[u] * tr[v];
      for (int i = f[u]; i < f[u + 1]; i++)
        for (int j = f[v]; j < f[v + 1]; j++) {
          int k = i * n + j;
          w += 2 * D[k] * (b * T[k] + e * D[k]);
        }
      for (int p = 0; p < 36; p++)
        w += Y[u * 36 + p] * Q[v * 36 + p];
      double g = G[u * na + v];
      w *= -g * g * g;
      for (int p = 0; p < 3; p++) {
        double z = w * (r[u * 3 + p] - r[v * 3 + p]);
        out[u * 3 + p] += z;
        out[v * 3 + p] -= z;
      }
    }
}
/* Block action on the leading dimension of row-major arrays.
   op=0 is A^(1/2), op=1 is A^(-1/2), A=diag_atom S. */
typedef struct {
  int n, diag;
  double v[256], w[16], op[2][256];
} Block;
static int blocks(int n, int na, const int *f, const double *S, Block *L) {
  for (int u = 0; u < na; u++) {
    Block *b = L + u;
    int a = f[u], z = b->n = f[u + 1] - a;
    double H[256], work[650];
    b->diag = 1;
    for (int i = 0; i < z; i++)
      for (int j = 0; j < z; j++) {
        double x = H[i * z + j] = S[(a + i) * n + a + j];
        if (i != j && x != 0)
          b->diag = 0;
      }
    if (b->diag) {
      for (int i = 0; i < z; i++) {
        double x = H[i * z + i];
        if (!(x > 1e-11))
          return -8;
        b->w[i] = sqrt(x);
      }
    } else {
      if (spectrum(z, H, b->v, b->w, work))
        return -8;
      for (int i = 0; i < z; i++)
        for (int j = 0; j < z; j++) {
          double x = 0, y = 0;
          for (int k = 0; k < z; k++) {
            double t = b->v[k * z + i] * b->v[k * z + j];
            x += t * b->w[k];
            y += t / b->w[k];
          }
          b->op[0][i * z + j] = x;
          b->op[1][i * z + j] = y;
        }
    }
  }
  return 0;
}
static void left(int n, int na, const int *f, Block *L, int op, const double *X,
                 double *Y) {
  for (int u = 0; u < na; u++) {
    Block *b = L + u;
    int z = b->n, a = f[u];
    for (int i = 0; i < z; i++) {
      double *y = Y + (a + i) * n;
      if (b->diag) {
        double v = op ? 1 / b->w[i] : b->w[i];
        for (int j = 0; j < n; j++)
          y[j] = v * X[(a + i) * n + j];
      } else {
        memset(y, 0, n * sizeof(double));
        for (int k = 0; k < z; k++) {
          double v = b->op[op][i * z + k];
          for (int j = 0; j < n; j++)
            y[j] += v * X[(a + k) * n + j];
        }
      }
    }
  }
}
static void sandwich(int n, int na, const int *f, Block *L, const double *X,
                     double *W, double *Y) {
  left(n, na, f, L, 1, X, W);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      Y[i * n + j] = W[j * n + i];
  left(n, na, f, L, 1, Y, W);
  for (int i = 0; i < n; i++)
    for (int j = 0; j <= i; j++)
      Y[i * n + j] = Y[j * n + i] = .5 * (W[i * n + j] + W[j * n + i]);
}
/* X=sqrt(M) D C, D=sqrt(A), M=D^-1 S D^-1.
   Dbar=sym(Ctilde_bar C^T - 2 D^-1 Mbar M). */
static void atomic_pull(int n, int na, const int *f, Block *L, const double *C,
                        const double *ctbar, const double *M, const double *MF,
                        double *gs) {
  for (int u = 0; u < na; u++) {
    Block *b = L + u;
    int z = b->n, a = f[u];
    double H[256], F[256], W[256];
    for (int i = 0; i < z; i++)
      for (int j = 0; j < z; j++) {
        const double *x = ctbar + (a + i) * n, *y = C + (a + j) * n,
                     *w = MF + (a + i) * n, *v = M + (a + j) * n;
        double s = 0;
        for (int k = 0; k < n; k++)
          s += x[k] * y[k] - 2 * w[k] * v[k];
        H[i * z + j] = s;
      }
    for (int i = 0; i < z; i++)
      for (int j = 0; j < i; j++)
        H[i * z + j] = H[j * z + i] = .5 * (H[i * z + j] + H[j * z + i]);
    if (!b->diag) {
      mm(NN, NN, z, z, z, 1, b->v, H, 0, W);
      mm(NN, TR, z, z, z, 1, W, b->v, 0, F);
    } else
      memcpy(F, H, z * z * sizeof(double));
    for (int i = 0; i < z; i++)
      for (int j = 0; j < z; j++)
        F[i * z + j] /= b->w[i] + b->w[j];
    if (!b->diag) {
      mm(TR, NN, z, z, z, 1, b->v, F, 0, W);
      mm(NN, NN, z, z, z, 1, W, b->v, 0, H);
    } else
      memcpy(H, F, z * z * sizeof(double));
    for (int i = 0; i < z; i++)
      for (int j = 0; j <= i; j++) {
        double x = gs[(a + i) * n + a + j] + .5 * (H[i * z + j] + H[j * z + i]);
        gs[(a + i) * n + a + j] = gs[(a + j) * n + a + i] = x;
      }
  }
}
size_t obm_bytes(int n, int na, const int *f) {
  size_t t = 0;
  for (int i = 0; i < na; i++) {
    int z = f[i + 1] - f[i];
    t += z * z;
  }
  return sizeof(Block) * na + sizeof(double) * (13ull * n * n + na * na +
                                                36 * na + 108 * t + 26 * n + 1);
}
static int evaluate(int reverse, void *buf, void *ctx, int n, int na,
                    const int *f, const double *r, const double *g,
                    const double *S, const double *C, const double *eps,
                    const double *occ, int o, double ref, const double *V,
                    int nt, const double *target, int k, double ax, int select,
                    int *ids, double *U, double *h, double *E, double *ci,
                    double *dm, double *gs, double *gc, double *ge, double *go,
                    double *gr) {
  if (!ctx || n < 6 || n > 4096 || na < 1 || na > n || f[0] || f[na] != n ||
      o < 3 || o > n - 3)
    return -1;
  int t = 0;
  for (int u = 0; u < na; u++) {
    int z = f[u + 1] - f[u];
    if (z < 1 || z > 16 || (!reverse && !(g[u] > 0)))
      return -2;
    t += z * z;
  }
  int m = n * n;
  if (!buf)
    return -3;
  Block *blocks0 = buf;
  double *vec = (double *)(blocks0 + na);
  double *X = vec + m, *D = X + m, *H = D + m, *Y = H + m, *T = Y + m,
         *F = T + m, *Z = F + m, *B = Z + m, *W = B + m,
         *G = W + 3 * m + 6 * n + 1, *Q = G + na * na, *L = Q + 36 * na,
         *M = L + 36 * t, *N = M + 36 * t, *A = N + 36 * t, *bar = A + 6 * n,
         *tmp = bar + 6 * n, *w = tmp + 6 * n, *p = w + n;
  double *metric = p + n;
  int rc = 0;
  double a = -.5 * (1 + ax), b = .5 * ax, d = .5 * ax, e = .25 - .5 * ax,
         ec = 0;
  if (reverse)
    goto pull;
  memset(Q, 0, na * 36 * sizeof(double));
  rc = blocks(n, na, f, S, blocks0);
  if (rc)
    goto done;
  sandwich(n, na, f, blocks0, S, W, metric);
  rc = spectrum(n, metric, vec, w, W);
  if (rc)
    goto done;
  left(n, na, f, blocks0, 0, C, W);
  mm(NN, NN, n, n, n, 1, vec, W, 0, B);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      W[i * n + j] = w[i] * B[i * n + j];
  mm(TR, NN, n, n, n, 1, vec, W, 0, X);
  if (select) {
    rc = obm_pair(n, o, X, nt, target, k, ids, U);
    if (rc)
      goto done;
  }
  obm_gamma(na, r, g, -1, G, NULL);
  for (int i = 0; i < n; i++) {
    p[i] = occ[i] - (i < o ? 2 : 0);
    if (i < o)
      for (int j = 0; j < 6; j++)
        p[i] += 2 * U[6 * i + j] * U[6 * i + j];
    ec -= p[i] * eps[i];
    for (int j = 0; j < 6; j++)
      tmp[i * 6 + j] = eps[i] * U[i * 6 + j];
  }
  for (int i = 0; i < m; i++)
    W[i] = X[i] * p[i % n];
  mm(NN, TR, n, n, n, 1, W, X, 0, D);
  mm(NN, NN, n, 6, n, 1, X, U, 0, A);
  jk(n, na, f, V, G, D, a, b, H);
  jk(n, na, f, V, G, D, d, e, Y);
  for (int i = 0; i < m; i++)
    ec += D[i] * Y[i];
  h[1332] = ref + ec;
  mm(TR, NN, 6, 6, n, 1, U, tmp, 0, h);
  mm(NN, NN, n, 6, n, 1, H, A, 0, tmp);
  mm(TR, NN, 6, 6, n, 1, A, tmp, 1, h);
  pairs(na, f, V, G, A, Q, L, M, h + 36);
  rc = obm_fastci(ctx, h, E, ci, dm);
  goto done;
pull:;
  for (int ch = 0; ch < 3;
       ch++, dm += 1333, gs += m, gc += m, ge += n, go += n, gr += 3 * na) {
    double delta = dm[1332];
    mm(NN, NN, n, 6, 6, 1, A, dm, 0, tmp);
    mm(NN, TR, n, n, 6, 1, tmp, A, 0, T);
    mm(NN, NN, n, 6, n, 2, H, tmp, 0, bar);
    mm(NN, NN, t, 36, 36, 2, M, dm + 36, 0, N);
    for (int u = 0, l = 0; u < na; u++)
      for (int i = f[u]; i < f[u + 1]; i++)
        for (int j = f[u]; j < f[u + 1]; j++, l++)
          for (int x = 0; x < 6; x++)
            for (int y = 0; y < 6; y++)
              bar[6 * i + x] += N[36 * l + 6 * x + y] * A[6 * j + y];
    direct(n, na, f, r, G, D, T, Q, dm + 36, a, b, d * delta, e * delta, gr);
    jk(n, na, f, V, G, T, a, b, F);
    if (delta)
      for (int i = 0; i < m; i++)
        F[i] += 2 * delta * Y[i];
    mm(NN, NN, n, n, n, 1, F, X, 0, Z);
    for (int i = 0; i < n; i++) {
      go[i] = -delta * eps[i];
      ge[i] = -delta * p[i];
      for (int x = 0; x < 6; x++)
        for (int y = 0; y < 6; y++)
          ge[i] += U[i * 6 + x] * dm[6 * x + y] * U[i * 6 + y];
    }
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) {
        int l = i * n + j;
        go[j] += X[l] * Z[l];
        Z[l] *= 2 * p[j];
      }
    mm(NN, TR, n, n, 6, 1, bar, U, 1, Z);
    /* Z = adjoint of X. Transform once, reuse for both pullbacks. */
    mm(NN, NN, n, n, n, 1, vec, Z, 0, W);
    mm(NN, TR, n, n, n, 1, W, B, 0, F);
    for (int i = 0; i < n; i++)
      for (int j = 0; j <= i; j++) {
        double x = .5 * (F[i * n + j] + F[j * n + i]) / (w[i] + w[j]);
        F[i * n + j] = F[j * n + i] = x;
      }
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        W[i * n + j] *= w[i];
    mm(TR, NN, n, n, n, 1, vec, W, 0, gc);
    mm(TR, NN, n, n, n, 1, vec, F, 0, W);
    mm(NN, NN, n, n, n, 1, W, vec, 0, F);
    sandwich(n, na, f, blocks0, F, W, gs);
    left(n, na, f, blocks0, 1, F, W);
    atomic_pull(n, na, f, blocks0, C, gc, metric, W, gs);
    left(n, na, f, blocks0, 0, gc, W);
    memcpy(gc, W, m * sizeof(double));
  }
done:
  return rc;
}

int obm_forward(void *ctx, void *work, int n, int na, const int *f,
                const double *r, const double *g, const double *S,
                const double *C, const double *eps, const double *occ, int o,
                double ref, const double *V, int nt, const double *target,
                int k, double ax, int select, int *ids, double *U, double *h,
                double *E, double *ci, double *dm) {
  return evaluate(0, work, ctx, n, na, f, r, g, S, C, eps, occ, o, ref, V, nt,
                  target, k, ax, select, ids, U, h, E, ci, dm, NULL, NULL, NULL,
                  NULL, NULL);
}
int obm_adjoint(void *work, int n, int na, const int *f, const double *r,
                const double *C, const double *eps, int o, const double *V,
                double ax, double *U, double *ci, double *dm, double *gs,
                double *gc, double *ge, double *go, double *gr, double *gref,
                double *tdm1) {
  if (!work || !gs || !gc || !ge || !go || !gr || !gref || !tdm1)
    return -1;
  for (int i = 0; i < 3; i++)
    gref[i] = dm[i * 1333 + 1332];
  obm_tdm1(ci, ci + 400, tdm1);
  return evaluate(1, work, work, n, na, f, r, NULL, NULL, C, eps, NULL, o, 0, V,
                  0, NULL, 0, ax, 0, NULL, U, NULL, NULL, ci, dm, gs, gc, ge,
                  go, gr);
}
#include "mrmap.h"
