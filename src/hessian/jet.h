// SPDX-License-Identifier: LGPL-3.0-or-later
// Coefficients of 1, a, b, ab in R[a,b]/(a^2,b^2).
typedef struct {
  double v, a, b, ab;
} J;
static inline int jzero(J x) {
  return !x.v && !x.a && !x.b && !x.ab;
}
static inline J jc(double v) { return (J){v, 0, 0, 0}; }
static inline J ja(J x, J y) {
  return (J){x.v + y.v, x.a + y.a, x.b + y.b, x.ab + y.ab};
}
static inline J js(J x, J y) {
  return (J){x.v - y.v, x.a - y.a, x.b - y.b, x.ab - y.ab};
}
static inline J jm(J x, J y) {
  return (J){x.v * y.v, x.a * y.v + x.v * y.a, x.b * y.v + x.v * y.b,
             x.ab * y.v + x.v * y.ab + (x.a * y.b + x.b * y.a)};
}
static inline J jd(J x, J y) {
  double v = x.v / y.v, a = (x.a - v * y.a) / y.v, b = (x.b - v * y.b) / y.v;
  return (J){v, a, b, (x.ab - v * y.ab - (a * y.b + b * y.a)) / y.v};
}
static inline J fun(J x, double v, double d, double h) {
  return (J){v, x.a * d, x.b * d, x.ab * d + x.a * x.b * h};
}
static inline J jexp(J x) {
  double y = exp(x.v);
  return fun(x, y, y, y);
}
static inline J jerf(J x) {
  double d = 2 / sqrt(PI) * exp(-x.v * x.v);
  return fun(x, erf(x.v), d, -2 * x.v * d);
}
static inline J jtanh(J x) {
  double t = tanh(x.v), d = 1 - t * t;
  return fun(x, t, d, -2 * t * d);
}
static inline J jfabs(J x) { return x.v < 0 ? js(jc(0), x) : x; }
static inline J jsqrt(J x) {
  double s = sqrt(x.v);
  // A structural zero contributes nothing. At a zero with nonzero
  // derivatives the square root has no regular jet. Signal it to gx_mixed.
  if (s == 0)
    return jzero(x) ? jc(0) : (J){0, NAN, NAN, NAN};
  return fun(x, s, .5 / s, -.25 / (s * s * s));
}
static inline J jpow(J x, J y) {
  double v = pow(x.v, y.v);
  if (!y.a && !y.b && !y.ab) {
    if (y.v == 0)
      return jc(1);
    if (y.v == 1)
      return x;
    if (x.v == 0 && !x.a && !x.b && !x.ab)
      return jc(v);
    return fun(x, v, y.v * pow(x.v, y.v - 1),
               y.v * (y.v - 1) * pow(x.v, y.v - 2));
  }
  J r = jexp(jm(y, fun(x, log(x.v), 1 / x.v, -1 / (x.v * x.v))));
  r.v = v;
  return r;
}
