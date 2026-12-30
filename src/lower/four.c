// SPDX-License-Identifier: LGPL-3.0-or-later
#include "blas.h"
#include "d4.inc"
#include "gx.h"
/* One real value and four independent first variations, no mixed products. */
typedef struct {
  double r, d[4];
} J;
static inline J constant(double x) { return (J){x, {0}}; }
static inline J plus(J a, J b) {
  a.r += b.r;
  for (int h = 0; h < 4; h++)
    a.d[h] += b.d[h];
  return a;
}
static inline J minus(J a, J b) {
  a.r -= b.r;
  for (int h = 0; h < 4; h++)
    a.d[h] -= b.d[h];
  return a;
}
static inline J times(J a, J b) {
  for (int h = 0; h < 4; h++)
    a.d[h] = a.r * b.d[h] + b.r * a.d[h];
  a.r *= b.r;
  return a;
}
#define mulD times
static inline J over(J a, J b) {
  a.r /= b.r;
  for (int h = 0; h < 4; h++)
    a.d[h] = (a.d[h] - a.r * b.d[h]) / b.r;
  return a;
}
static inline J chain(double x, double y, J a) {
  a.r = x;
  for (int h = 0; h < 4; h++)
    a.d[h] *= y;
  return a;
}
static inline J expJ(J a) {
  double x = exp(a.r);
  return chain(x, x, a);
}
static inline J erfJ(J a) {
  return chain(erf(a.r), 2 / sqrt(PI) * exp(-a.r * a.r), a);
}
static inline J tanhD(J a) {
  double x = tanh(a.r);
  return chain(x, 1 - x * x, a);
}
static _Thread_local double *work;
static void pack(int m, const J *A, double *B, int t) {
  int l = m * m;
  for (int i = 0; i < l; i++) {
    int j = t ? (i % m) * m + i / m : i;
    B[j] = A[i].r;
    for (int h = 0; h < 4; h++)
      B[(h + 1) * l + j] = A[i].d[h];
  }
}
static void unpack(int m, const double *B, J *A, int t) {
  int l = m * m;
  for (int i = 0; i < l; i++) {
    int j = t ? (i % m) * m + i / m : i;
    A[i].r = B[j];
    for (int h = 0; h < 4; h++)
      A[i].d[h] = B[(h + 1) * l + j];
  }
}
static void jright(int m, const J *A, const double *S, J *C) {
  double *y = work + 5 * m * m;
  pack(m, A, work, 0);
  wide(m, 5, 0, work, S, y);
  unpack(m, y, C, 0);
}
static void jleft(int m, const double *S, const J *A, J *C) {
  double *y = work + 5 * m * m;
  pack(m, A, work, 1);
  wide(m, 5, 1, work, S, y);
  unpack(m, y, C, 1);
}
static void ex_matmul(int m, const J *A, const J *B, J *C) {
  int l = m * m;
  double *a = work, *b = a + 5 * l, *y = b + 5 * l;
  pack(m, A, a, 0);
  pack(m, B, b, 0);
  wide(m, 5, 0, a, b, y);
  for (int h = 1; h <= 4; h++)
    mmul(m, 0, 0, a, b + h * l, y + h * l, 1);
  unpack(m, y, C, 0);
}
#include "four.h"
static inline double project(J a, double w, int h) { return w * a.r + a.d[h]; }
int fixed_four(const G *g, const double *P, const double *f, const double *w,
               double **bar, double **cn, double **grad) {
  int n = g->n, m = g->m, l = m * m, s = g->s, err = 1;
  J *p = calloc(2 * l + 24 * n + 2 * s, sizeof(J));
  if (!p)
    return 1;
  work = malloc(15 * l * sizeof(double));
  if (!work) {
    free(p);
    return 1;
  }
  bx = p + l;
  bcn = bx + 3 * n;
  bs = bcn + n;
  J *q = bs + l, *qa = q + s, *d = qa + n, *t = d + 3 * n, *v = t + 6 * n,
    *va = v + s, *vd = va + n, *vt = vd + 3 * n;
  for (int i = 0; i < l; i++) {
    p[i].r = P[i];
    for (int h = 0; h < 4; h++)
      p[i].d[h] = f[h * l + i];
  }
  for (int i = 0; i < m; i++) {
    int sh = g->shell[i], k = g->atom[sh];
    for (int j = 0; j < 10; j++) {
      const double *row = (j == 0   ? g->S
                           : j <= 3 ? g->D + (j - 1) * l
                                    : g->Q + (j - 4) * l) +
                          i * m;
      J sum = constant(0);
      for (int a = 0; a < m; a++)
        sum = plus(sum, times(p[i * m + a], constant(row[a])));
      if (!j)
        q[sh] = plus(q[sh], sum);
      else if (j <= 3)
        d[3 * k + j - 1] = minus(d[3 * k + j - 1], sum);
      else
        t[6 * k + j - 4] = minus(t[6 * k + j - 4], sum);
    }
  }
  for (int i = 0; i < s; i++) {
    q[i] = minus(constant(SHELL(g, i).refocc), q[i]);
    qa[g->atom[i]] = plus(qa[g->atom[i]], q[i]);
  }
  if (!isfinite(four_electro(g, q, v)) ||
      !isfinite(four_exchange(g, p, q, v)) ||
      !isfinite(four_aes(g, qa, d, t, va, vd, vt)) ||
      !isfinite(four_dispdual(g, qa, va)))
    goto end;
  for (int h = 0; h < 4; h++) {
    double weight = h < 3 ? w[h] : 0;
    for (int i = 0; i < 3 * n; i++)
      grad[h][i] += project(bx[i], weight, h);
    for (int i = 0; i < n; i++)
      cn[h][i] += project(bcn[i], weight, h);
    for (int i = 0; i < l; i++) {
      int sh = g->shell[i / m], k = g->atom[sh];
      bar[h][i] +=
          project(minus(bs[i], times(p[i], plus(v[sh], va[k]))), weight, h);
      for (int j = 0; j < 3; j++)
        bar[h][(j + 1) * l + i] -=
            project(times(p[i], vd[3 * k + j]), weight, h);
      for (int j = 0; j < 6; j++)
        bar[h][(j + 4) * l + i] -=
            project(times(p[i], vt[6 * k + j]), weight, h);
      bar[h][10 * l + i] = project(p[i], weight, h);
    }
  }
  err = 0;
end:
  free(p);
  free(work);
  work = NULL;
  bx = bcn = bs = NULL;
  return err;
}
