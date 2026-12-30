#include <math.h>
/* Difference quotient for n=2/(1+exp((e-mu)/kt)).
   Equivalent to -sinhc((b-a)/(2kt))/(2kt cosh(x/2) cosh(y/2)).
   All exponential arguments are non-positive. */
double gx_fermi_div(double a, double b, double mu, double kt) {
  if (!(kt > 0))
    return NAN;
  long double lo = fmin(a, b), hi = fmax(a, b), x = (lo - mu) / (2.L * kt),
              y = (hi - mu) / (2.L * kt), z = (hi - lo) / (2.L * kt);
  if (fabsl(x) > 40 || fabsl(y) > 40) {
    long double t = expl(2 * (fminl(y, 0) - fmaxl(x, 0))) /
                    ((1 + expl(-2 * fabsl(x))) * (1 + expl(-2 * fabsl(y))));
    return -2 * t * (z ? -expm1l(-2 * z) / (2 * z) : 1) / kt;
  }
  long double zz = z * z,
              sc = z < 1e-4L ? 1 + zz * (1.L / 6 + zz * (1.L / 120 + zz / 5040))
                             : sinhl(z) / z;
  return -sc / (2 * kt * coshl(x) * coshl(y));
}
static double chemical(int m, const double *e, const double *n, double k) {
  double w = 0, mu = 0;
  int h = 0;
  for (int i = 0; i < m; i++) {
    if (n[i] >= 1)
      h++;
    double t = n[i] * (2 - n[i]);
    if (t > w) {
      w = t;
      mu = e[i] - k * log((2 - n[i]) / n[i]);
    }
  }
  return w > 0 ? mu : .5 * (e[h ? h - 1 : 0] + e[h < m ? h : m - 1]);
}
