#include "obm.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define PI 3.14159265358979323846
/* Solid harmonics with angular norm sqrt(4 pi/(2l+1)), PySCF order. */
typedef struct {
  int x, y, z;
  double c;
} term;
static const term pol[16][4] = {
    {{0, 0, 0, 1}},
    {{1, 0, 0, 1}},
    {{0, 1, 0, 1}},
    {{0, 0, 1, 1}},
    {{1, 1, 0, 1.7320508075688772}},
    {{0, 1, 1, 1.7320508075688772}},
    {{0, 0, 2, 1}, {2, 0, 0, -.5}, {0, 2, 0, -.5}},
    {{1, 0, 1, 1.7320508075688772}},
    {{2, 0, 0, .8660254037844386}, {0, 2, 0, -.8660254037844386}},
    {{2, 1, 0, 2.3717082451262845}, {0, 3, 0, -.7905694150420949}},
    {{1, 1, 1, 3.872983346207417}},
    {{0, 1, 2, 2.449489742783178},
     {2, 1, 0, -.6123724356957945},
     {0, 3, 0, -.6123724356957945}},
    {{0, 0, 3, 1}, {2, 0, 1, -1.5}, {0, 2, 1, -1.5}},
    {{1, 0, 2, 2.449489742783178},
     {3, 0, 0, -.6123724356957945},
     {1, 2, 0, -.6123724356957945}},
    {{2, 0, 1, 1.9364916731037085}, {0, 2, 1, -1.9364916731037085}},
    {{3, 0, 0, .7905694150420949}, {1, 2, 0, -2.3717082451262845}}};
static int norm(int ns, const int *l, const int *o, const double *e,
                const double *c, double *w) {
  int n = 0;
  for (int s = 0; s < ns; s++) {
    if (l[s] < 0 || l[s] > 3 || o[s] >= o[s + 1])
      return -1;
    double v = 0, p = l[s] + 1.5;
    for (int i = o[s]; i < o[s + 1]; i++) {
      if (!(e[i] > 0) || !isfinite(c[i]))
        return -1;
      w[i] = c[i] * sqrt(2 * pow(2 * e[i], p) / tgamma(p));
      for (int j = o[s]; j <= i; j++)
        v += (i == j ? 1 : 2) * c[i] * c[j] *
             pow(2 * sqrt(e[i] * e[j]) / (e[i] + e[j]), p);
    }
    if (!(v > 1e-24))
      return -1;
    for (int i = o[s]; i < o[s + 1]; i++)
      w[i] /= sqrt(v);
    n += 2 * l[s] + 1;
  }
  return n;
}
int obm_overlap(int ns, const int *l, const int *o, const double *e,
                const double *c, const double *r, double *S, double *dS) {
  if (ns <= 0 || !l || !o || !e || !c || !r || !S || o[0] || o[ns] <= 0)
    return -1;
  double *w = malloc(sizeof(double) * o[ns]);
  if (!w)
    return -2;
  int n = norm(ns, l, o, e, c, w);
  if (n < 0) {
    free(w);
    return -1;
  }
  size_t nn = (size_t)n * n;
  memset(S, 0, sizeof(double) * nn);
  if (dS)
    memset(dS, 0, sizeof(double) * 3 * nn);
  int u = 0;
  for (int a = 0; a < ns; u += 2 * l[a] + 1, a++) {
    int v = 0;
    for (int b = 0; b <= a; v += 2 * l[b] + 1, b++) {
      double R[3], rr = 0;
      for (int k = 0; k < 3; k++) {
        R[k] = r[3 * a + k] - r[3 * b + k];
        rr += R[k] * R[k];
      }
      double pref = sqrt((2 * l[a] + 1) * (2 * l[b] + 1)) / (4 * PI);
      for (int i = o[a]; i < o[a + 1]; i++)
        for (int j = o[b]; j < o[b + 1]; j++) {
          double p = e[i] + e[j], h = .5 / p,
                 f = w[i] * w[j] * pref * pow(PI / p, 1.5) *
                     exp(-rr * e[i] * e[j] / p);
          double T[3][5][4] = {0};
          for (int k = 0; k < 3; k++) {
            double A = -R[k] * e[j] / p, B = R[k] * e[i] / p;
            T[k][0][0] = 1;
            for (int y = 1; y <= l[b]; y++)
              T[k][0][y] = B * T[k][0][y - 1] +
                           (y > 1 ? (y - 1) * h * T[k][0][y - 2] : 0);
            for (int x = 1; x <= l[a] + (dS != NULL); x++)
              for (int y = 0; y <= l[b]; y++)
                T[k][x][y] = A * T[k][x - 1][y] +
                             (x > 1 ? (x - 1) * h * T[k][x - 2][y] : 0) +
                             (y ? y * h * T[k][x - 1][y - 1] : 0);
          }
          for (int x = 0; x <= 2 * l[a]; x++)
            for (int y = 0; y <= 2 * l[b]; y++) {
              int ix = (u + x) * n + v + y;
              for (const term *t = pol[l[a] * l[a] + x]; t->c; t++)
                for (const term *s = pol[l[b] * l[b] + y]; s->c; s++) {
                  int q[] = {t->x, t->y, t->z}, z[] = {s->x, s->y, s->z};
                  double m[] = {T[0][q[0]][z[0]], T[1][q[1]][z[1]],
                                T[2][q[2]][z[2]]},
                         g = f * t->c * s->c;
                  S[ix] += g * m[0] * m[1] * m[2];
                  if (dS)
                    for (int k = 0; k < 3; k++)
                      dS[k * nn + ix] +=
                          g * m[(k + 1) % 3] * m[(k + 2) % 3] *
                          (2 * e[i] * T[k][q[k] + 1][z[k]] -
                           (q[k] ? q[k] * T[k][q[k] - 1][z[k]] : 0));
                }
            }
        }
      if (a != b)
        for (int x = u; x <= u + 2 * l[a]; x++)
          for (int y = v; y <= v + 2 * l[b]; y++) {
            S[y * n + x] = S[x * n + y];
            if (dS)
              for (int k = 0; k < 3; k++)
                dS[k * nn + y * n + x] = -dS[k * nn + x * n + y];
          }
    }
  }
  free(w);
  return 0;
}
/* Multipole expansion via Cartesian moments of the Legendre addition kernel.
 * m_i,j(a,b,c) integrates Y_i Y_j x^a y^b z^c over the unit sphere. */
static long double df(int n) {
  long double f = 1;
  for (; n > 0; n -= 2)
    f *= n;
  return f;
}
static long double fac(int n) {
  long double f = 1;
  for (; n > 1; n--)
    f *= n;
  return f;
}
static long double moment(int i, int j, int a, int b, int c) {
  long double x = 0;
  for (const term *t = pol[i]; t->c; t++)
    for (const term *s = pol[j]; s->c; s++) {
      int u = a + t->x + s->x, v = b + t->y + s->y, w = c + t->z + s->z;
      if ((u | v | w) & 1)
        continue;
      x += (long double)t->c * s->c * df(u - 1) * df(v - 1) * df(w - 1) /
           df(u + v + w + 1);
    }
  return x * sqrtl((2 * (int)sqrt(i) + 1) * (2 * (int)sqrt(j) + 1));
}
static long double radial(int A, int B, int k, long double p, long double q) {
  /* r1<r2, integrate r2 analytically: (B-k)/2 is a positive integer */
  int m = (B - k) / 2;
  long double a = (A + k + 1) * .5L, term = tgammal(a) / powl(p + q, a),
              sum = term;
  for (int j = 1; j < m; j++) {
    term *= q * (a + j - 1) / (j * (p + q));
    sum += term;
  }
  return sum * fac(m - 1) / (4 * powl(q, m));
}
static int idx(int i, int j) {
  return i >= j ? i * (i + 1) / 2 + j : j * (j + 1) / 2 + i;
}
int obm_eri(int ns, const int *l, const int *o, const double *e,
            const double *c, double *out) {
  if (ns <= 0 || ns > 8 || !l || !o || !e || !c || !out || o[0] || o[ns] <= 0)
    return -1;
  double *w = malloc(sizeof(double) * o[ns]);
  if (!w)
    return -2;
  int n = norm(ns, l, o, e, c, w);
  if (n < 0) {
    free(w);
    return -1;
  }
  int sh[56], id[56], h = 0;
  for (int a = 0; a < ns; a++)
    for (int u = 0; u <= 2 * l[a]; u++) {
      id[h] = l[a] * l[a] + u;
      sh[h++] = a;
    }
  long double R[36][36][7] = {0};
  for (int a = 0; a < ns; a++)
    for (int b = 0; b <= a; b++)
      for (int d = 0; d <= a; d++)
        for (int f = 0; f <= d; f++) {
          int I = idx(a, b), J = idx(d, f), A = l[a] + l[b] + 2,
              B = l[d] + l[f] + 2;
          if (I < J || ((A + B) & 1))
            continue;
          for (int k = abs(l[a] - l[b]); k <= A - 2; k += 2) {
            if (k < abs(l[d] - l[f]) || k > B - 2)
              continue;
            long double val = 0;
            for (int i = o[a]; i < o[a + 1]; i++)
              for (int j = o[b]; j < o[b + 1]; j++)
                for (int t = o[d]; t < o[d + 1]; t++)
                  for (int u = o[f]; u < o[f + 1]; u++) {
                    long double p = e[i] + e[j], q = e[t] + e[u];
                    val += (long double)w[i] * w[j] * w[t] * w[u] *
                           (radial(A, B, k, p, q) + radial(B, A, k, q, p));
                  }
            R[I][J][k] = R[J][I][k] = val;
          }
        }
  free(w);
  long double M[136][84] = {0}, L[7][7] = {0};
  int start[8], u = 0;
  L[0][0] = 1;
  L[1][1] = 1;
  for (int k = 2; k <= 6; k++)
    for (int t = 0; t <= k; t++)
      L[k][t] =
          ((t ? (2 * k - 1) * L[k - 1][t - 1] : 0) - (k - 1) * L[k - 2][t]) / k;
  for (int t = 0; t <= 6; t++) {
    start[t] = u;
    for (int a = 0; a <= t; a++)
      for (int b = 0; b <= t - a; b++, u++) {
        int z = t - a - b;
        long double g = sqrtl(fac(t) / (fac(a) * fac(b) * fac(z)));
        for (int i = 0; i < n; i++)
          for (int j = 0; j <= i; j++)
            M[idx(id[i], id[j])][u] = g * moment(id[i], id[j], a, b, z);
      }
  }
  start[7] = u;
  for (int i = 0; i < n; i++)
    for (int j = 0; j <= i; j++)
      for (int x = 0; x <= i; x++)
        for (int y = 0; y <= x; y++) {
          if (idx(x, y) > idx(i, j))
            continue;
          long double *r = R[idx(sh[i], sh[j])][idx(sh[x], sh[y])], v = 0;
          const long double *a = M[idx(id[i], id[j])],
                            *b = M[idx(id[x], id[y])];
          for (int t = 0; t <= 6; t++) {
            long double coef = 0;
            for (int k = t; k <= 6; k += 2)
              coef += L[k][t] * r[k];
            if (coef)
              for (int p = start[t]; p < start[t + 1]; p++)
                v += coef * a[p] * b[p];
          }
          int ij[2] = {i * n + j, j * n + i}, xy[2] = {x * n + y, y * n + x};
          for (int p = 0; p < 2; p++)
            for (int q = 0; q < 2; q++)
              out[ij[p] * n * n + xy[q]] = out[xy[q] * n * n + ij[p]] =
                  (double)v;
        }
  return 0;
}
int obm_s(int na, const int *Z, const double *r, int ns, const int *atom,
          const int *l, const int *np, const int *off, const double *e,
          const double *c, int n, double *S, double *d) {
  if (ns < 1 || na < 1 || n < 1)
    return -1;
  int o[ns + 1], m = 0;
  o[0] = 0;
  double x[3 * ns];
  for (int i = 0; i < ns; i++) {
    int a = atom[i];
    if (a < 0 || a >= na || Z[a] < 1 || Z[a] > 103 || np[i] < 1 ||
        off[i] != o[i] || l[i] < 0 || l[i] > 3)
      return -2;
    o[i + 1] = o[i] + np[i];
    m += 2 * l[i] + 1;
    memcpy(x + 3 * i, r + 3 * a, 3 * sizeof(double));
  }
  return m == n ? obm_overlap(ns, l, o, e, c, x, S, d) : -3;
}
int obm_cart(int l, int n, const double *cart, double *sph) {
  if (l != 2 && l != 3)
    return -1;
  const int mon[][3] = {{2, 0, 0}, {0, 2, 0}, {0, 0, 2}, {1, 1, 0},
                        {1, 0, 1}, {0, 1, 1}, {3, 0, 0}, {0, 3, 0},
                        {0, 0, 3}, {1, 2, 0}, {2, 1, 0}, {2, 0, 1},
                        {1, 0, 2}, {0, 1, 2}, {0, 2, 1}, {1, 1, 1}};
  int m = l == 2 ? 6 : 10;
  double T[10][7] = {0};
  for (int i = 0; i < m; i++) {
    const int *u = mon[i + (l == 3 ? 6 : 0)];
    for (int j = 0; j < 2 * l + 1; j++)
      for (int k = 0; k < 4; k++) {
        term t = pol[l * l + j][k];
        if (t.x == u[0] && t.y == u[1] && t.z == u[2])
          T[i][j] += t.c;
      }
  }
  /* Left inverse T^t G with exact monomial metric on the sphere. */
  double W[7][10] = {0};
  for (int i = 0; i < m; i++)
    for (int k = 0; k < m; k++) {
      double g = 1 / df(2 * l - 1);
      for (int a = 0; a < 3; a++) {
        int t = mon[i + (l == 3 ? 6 : 0)][a] + mon[k + (l == 3 ? 6 : 0)][a];
        g *= t % 2 ? 0 : df(t - 1);
      }
      for (int j = 0; j < 2 * l + 1; j++)
        W[j][k] += T[i][j] * g;
    }
  for (int j = 0; j < 2 * l + 1; j++)
    for (int a = 0; a < n; a++) {
      double s = 0;
      for (int k = 0; k < m; k++)
        s += W[j][k] * cart[k * n + a];
      sph[j * n + a] = s;
    }
  for (int i = 0; i < m; i++)
    for (int a = 0; a < n; a++) {
      double s = 0;
      for (int j = 0; j < 2 * l + 1; j++)
        s += T[i][j] * sph[j * n + a];
      if (fabs(s - cart[i * n + a]) > 1e-8)
        return -2;
    }
  return 0;
}
/* Contract all three cotangents with dS in one pass over shell pairs.
   For s,p pairs collect primitive radial sums before expanding components. */
int obm_trace(int na, const double *r, int ns, const int *atom, const int *l,
              const int *np, const int *off, const double *e, const double *c,
              int n, const double *gs, double *out) {
  if (ns < 1 || ns > n || n > 4096 || na < 1)
    return -1;
  int o[ns + 1], start[ns + 1];
  o[0] = start[0] = 0;
  for (int a = 0; a < ns; a++) {
    if (atom[a] < 0 || atom[a] >= na || off[a] != o[a] || np[a] < 1 ||
        np[a] > 128 || l[a] < 0 || l[a] > 3)
      return -2;
    o[a + 1] = o[a] + np[a];
    start[a + 1] = start[a] + 2 * l[a] + 1;
  }
  double w[o[ns]];
  if (norm(ns, l, o, e, c, w) != n)
    return -3;
  memset(out, 0, 9 * na * sizeof(double));
  for (int a = 1; a < ns; a++)
    for (int b = 0; b < a; b++) {
      int u = atom[a], v = atom[b];
      if (u == v)
        continue;
      double R[3], rr = 0, F[3][7][7];
      for (int k = 0; k < 3; k++) {
        R[k] = r[3 * u + k] - r[3 * v + k];
        rr += R[k] * R[k];
      }
      if (l[a] < 2 && l[b] < 2) {
        double y = 0, dy = 0, dh = 0,
               pref = sqrt((2 * l[a] + 1) * (2 * l[b] + 1)) * sqrt(PI) / 4;
        double sp[3];
        obm_sp(np[a], np[b], e + o[a], e + o[b], w + o[a], w + o[b], l[a], l[b],
               pref, rr, sp);
        y = sp[0];
        dy = sp[1];
        dh = sp[2];
        for (int k = 0; k < 3; k++)
          for (int i = 0; i <= 2 * l[a]; i++)
            for (int j = 0; j <= 2 * l[b]; j++) {
              double x = l[a] ? R[i] : 1, z = l[b] ? R[j] : 1;
              F[k][i][j] = dy * R[k] * x * z +
                           y * ((l[a] && i == k) * z + (l[b] && j == k) * x) +
                           (l[a] && l[b] && i == j ? dh * R[k] : 0);
            }
      } else {
        /* d/f: same Gaussian recurrence as obm_overlap but only the requested
         * block. */
        double pref = sqrt((2 * l[a] + 1) * (2 * l[b] + 1)) / (4 * PI);
        memset(F, 0, sizeof F);
        for (int i = o[a]; i < o[a + 1]; i++)
          for (int j = o[b]; j < o[b + 1]; j++) {
            double q = 1 / (e[i] + e[j]), h = q * .5,
                   f = w[i] * w[j] * pref * PI * q * sqrt(PI * q) *
                       exp(-rr * e[i] * e[j] * q);
            double T[3][5][4] = {0};
            for (int k = 0; k < 3; k++) {
              double A = -R[k] * e[j] * q, B = R[k] * e[i] * q;
              T[k][0][0] = 1;
              for (int y = 1; y <= l[b]; y++)
                T[k][0][y] = B * T[k][0][y - 1] +
                             (y > 1 ? (y - 1) * h * T[k][0][y - 2] : 0);
              for (int x = 1; x <= l[a] + 1; x++)
                for (int y = 0; y <= l[b]; y++)
                  T[k][x][y] = A * T[k][x - 1][y] +
                               (x > 1 ? (x - 1) * h * T[k][x - 2][y] : 0) +
                               (y ? y * h * T[k][x - 1][y - 1] : 0);
            }
            for (int x = 0; x <= 2 * l[a]; x++)
              for (int y = 0; y <= 2 * l[b]; y++)
                for (const term *t = pol[l[a] * l[a] + x]; t->c; t++)
                  for (const term *s = pol[l[b] * l[b] + y]; s->c; s++) {
                    int a1[] = {t->x, t->y, t->z}, a2[] = {s->x, s->y, s->z};
                    double z[3];
                    for (int k = 0; k < 3; k++)
                      z[k] = T[k][a1[k]][a2[k]];
                    for (int k = 0; k < 3; k++)
                      F[k][x][y] +=
                          f * t->c * s->c * z[(k + 1) % 3] * z[(k + 2) % 3] *
                          (2 * e[i] * T[k][a1[k] + 1][a2[k]] -
                           (a1[k] ? a1[k] * T[k][a1[k] - 1][a2[k]] : 0));
                  }
          }
      }
      for (int ch = 0; ch < 3; ch++)
        for (int k = 0; k < 3; k++) {
          double z = 0;
          for (int i = 0; i <= 2 * l[a]; i++)
            for (int j = 0; j <= 2 * l[b]; j++)
              z += 2 * F[k][i][j] *
                   gs[(ch * n + start[a] + i) * n + start[b] + j];
          out[3 * (ch * na + u) + k] += z;
          out[3 * (ch * na + v) + k] -= z;
        }
    }
  return 0;
}
