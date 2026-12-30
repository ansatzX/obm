#include "obm.h"
#include <math.h>
#include <stdlib.h>
static double dot(int n, const double *x, const double *y) {
  double a = 0;
  for (int i = 0; i < n; i++)
    a += x[i] * y[i];
  return a;
}
static void orth(int n, double *x, const double *g, const double *h) {
  double a = dot(n, x, g), b = dot(n, x, h);
  for (int i = 0; i < n; i++)
    x[i] -= a * g[i] + b * h[i];
}
/* Constrained inverse BFGS using both branching directions. */
int obm_step(int n, int seam, int hist, double gap, double limit,
              const double *grad, const double *coupling, double *B,
              double *last, double *step, double *score) {
  double g[n], h[n], p[n], y[n], z[n], a[n], b[n];
  for (int i = 0; i < n; i++) {
    g[i] = seam ? grad[n + i] - grad[i] : 0;
    h[i] = seam ? coupling[i] : 0;
    p[i] = seam ? .5 * (grad[n + i] + grad[i]) : grad[i];
  }
  double gn = sqrt(dot(n, g, g)), delta = 0;
  if (seam) {
    if (!(gn > 1e-10))
      return 1;
    delta = gap / gn;
    for (int i = 0; i < n; i++)
      g[i] /= gn;
    double r = dot(n, g, h);
    for (int i = 0; i < n; i++)
      h[i] -= r * g[i];
    double hn = sqrt(dot(n, h, h));
    if (!(hn > 1e-10))
      return 2;
    for (int i = 0; i < n; i++)
      h[i] /= hn;
    score[2] = gn;
    score[3] = hn;
  }
  orth(n, p, g, h);
  score[0] = sqrt(dot(n, p, p) / n);
  for (int i = 0; i < n; i++) {
    y[i] = p[i] - last[i];
    last[i] = p[i];
  }
  if (hist) {
    for (int i = 0; i < n; i++)
      z[i] = dot(n, B + i * n, y);
    double t = dot(n, step, y), d = dot(n, y, z);
    if (t > 1e-10 && d > 0 && t > .05 * d) {
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          B[i * n + j] += ((1 + d / t) * step[i] * step[j] - z[i] * step[j] -
                           step[i] * z[j]) /
                          t;
    }
  }
  for (int i = 0; i < n; i++) {
    step[i] = -dot(n, B + i * n, p);
    a[i] = dot(n, B + i * n, g);
    b[i] = dot(n, B + i * n, h);
  }
  if (seam) {
    double aa = dot(n, a, g), ab = dot(n, a, h), bb = dot(n, b, h),
           u = dot(n, g, step) + delta, v = dot(n, h, step),
           det = aa * bb - ab * ab;
    if (!(det > 0))
      return 3;
    for (int i = 0; i < n; i++)
      step[i] -= ((u * bb - v * ab) * a[i] + (v * aa - u * ab) * b[i]) / det;
  }
  double norm = sqrt(dot(n, step, step));
  score[1] = norm;
  if (!isfinite(norm))
    return 4;
  if (norm > limit)
    for (int i = 0; i < n; i++)
      step[i] *= limit / norm;
  return 0;
}
