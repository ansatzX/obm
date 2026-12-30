// Independent validation only: physical electron determinants in interleaved
// spin order. No particle-hole links, no orbital fourth-order array.
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
extern void dsyevr_(char *, char *, char *, int *, double *, int *, double *,
                    double *, int *, int *, double *, int *, double *, double *,
                    int *, int *, double *, int *, int *, int *, int *);
static int n, r;
static const double *B, *W;
static double eri(int i, int j, int k, int l) {
  if (((i ^ j) | (k ^ l)) & 1)
    return 0;
  const double *x = B + (i / 2 * n + j / 2) * r,
               *y = W + (k / 2 * n + l / 2) * r;
  double v = 0;
  for (int t = 0; t < r; t++)
    v += x[t] * y[t];
  return v;
}
static int phase(int a, int i) {
  int s = 1;
  a &= (1 << i) - 1;
  while (a) {
    a &= a - 1;
    s = -s;
  }
  return s;
}
static int lookup(int d, int *det, int x) {
  int a = 0, b = d;
  while (a < b) {
    int k = (a + b) / 2;
    if (det[k] < x)
      a = k + 1;
    else
      b = k;
  }
  return a < d && det[a] == x ? a : -1;
}
static void add(int u, int v, double z, int *col, int *len, double *U,
                double *H, int m) {
  if (!z)
    return;
  for (int i = 0; i < len[u]; i++)
    for (int j = 0; j < len[v]; j++)
      H[(col[u] + i) * m + col[v] + j] += U[14 * u + i] * U[14 * v + j] * z;
}
int physical(int N, int c, int R, double *f, double *b, double *w, int d,
             int *det, int *col, int *len, double *U, int m, double *E) {
  if (N > 14 || m > 5000 || m < 2)
    return 1;
  n = N;
  r = R;
  B = b;
  W = w;
  double *H = calloc((size_t)m * m, sizeof(double));
  if (!H)
    return 2;
  double h[n * n], ec = 0;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      double v = f[i * n + j];
      for (int k = 0; k < c; k++)
        v -= 2 * eri(2 * i, 2 * j, 2 * k, 2 * k) -
             eri(2 * i, 2 * k, 2 * k, 2 * j);
      h[i * n + j] = v;
      if (i == j && i < c)
        ec -= v + f[i * n + j];
    }
  for (int u = 0; u < d; u++) {
    int a = det[u];
    double val = ec;
    for (int i = 0; i < 2 * n; i++)
      if (a >> i & 1) {
        val += h[i / 2 * n + i / 2];
        for (int j = 0; j < i; j++)
          if (a >> j & 1)
            val += eri(i, i, j, j) - eri(i, j, j, i);
        int x = a ^ (1 << i), s = phase(a, i);
        for (int p = i % 2; p < 2 * n; p += 2)
          if (!(a >> p & 1)) {
            int v = lookup(d, det, x | (1 << p));
            if (v < 0)
              continue;
            double y = h[p / 2 * n + i / 2];
            for (int j = 0; j < 2 * n; j++)
              if (x >> j & 1)
                y += eri(p, i, j, j) - eri(p, j, j, i);
            add(v, u, y * s * phase(x, p), col, len, U, H, m);
          }
        for (int j = 0; j < i; j++)
          if (x >> j & 1) {
            int y = x ^ (1 << j), sg = s * phase(x, j);
            for (int p = 0; p < 2 * n; p++)
              if (!(a >> p & 1))
                for (int q = 0; q < p; q++)
                  if (!(a >> q & 1) &&
                      ((p & 1) + (q & 1) == (i & 1) + (j & 1))) {
                    int z = y | (1 << q), v = lookup(d, det, z | (1 << p));
                    if (v < 0)
                      continue;
                    double t = eri(p, i, q, j) - eri(p, j, q, i);
                    add(v, u, t * sg * phase(y, q) * phase(z, p), col, len, U,
                        H, m);
                  }
          }
      }
    add(u, u, val, col, len, U, H, m);
  }
  int l = 1, j = 2, k = 0, info = 0, iw[10 * m], lw = 30 * m, li = 10 * m,
      sup[4];
  double work[lw], tol = 0, vec[1], ev[m], lo = 0, hi = 0;
  dsyevr_("N", "I", "U", &m, H, &m, &lo, &hi, &l, &j, &tol, &k, ev, vec, &l,
          sup, work, &lw, iw, &li, &info);
  free(H);
  if (info || k != 2)
    return 3;
  E[0] = ev[0];
  E[1] = ev[1];
  return 0;
}
