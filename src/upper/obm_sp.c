#include <math.h>
/* Vectorizable tightly packed primitive contraction; caller passes
   positive finite exponents, normalized weights and a finite squared radius. */
void obm_sp(int na, int nb, const double *a, const double *b, const double *wa,
            const double *wb, int la, int lb, double pref, double rr,
            double *out) {
  double y = 0, dy = 0, dh = 0;
  if (na <= 9 && nb <= 9) {
    double m[88], c[88], x[88], z[88];
    int k = 0;
    for (int i = 0; i < na; i++)
      for (int j = 0; j < nb; j++, k++) {
        double q = 1 / (a[i] + b[j]);
        m[k] = -a[i] * b[j] * q;
        c[k] = wa[i] * wb[j] * q * sqrt(q);
        x[k] = (la ? -q * b[j] : 1) * (lb ? q * a[i] : 1);
        z[k] = q;
      }
    while (k % 8) {
      m[k] = c[k] = x[k] = z[k] = 0;
      k++;
    }
    for (int i = 0; i < k; i++) {
      double v = c[i] * exp(m[i] * rr);
      y += v * x[i];
      dy += m[i] * v * x[i];
      dh += v * z[i] * m[i];
    }
  } else {
    for (int i = 0; i < na; i++)
      for (int j = 0; j < nb; j++) {
        double q = 1 / (a[i] + b[j]), m = -a[i] * b[j] * q,
               v = wa[i] * wb[j] * q * sqrt(q) * exp(m * rr);
        double f = v * (la ? -q * b[j] : 1) * (lb ? q * a[i] : 1);
        y += f;
        dy += m * f;
        dh += v * q * m;
      }
  }
  out[0] = pref * y;
  out[1] = 2 * pref * dy;
  out[2] = pref * dh;
}
