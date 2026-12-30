// SPDX-License-Identifier: LGPL-3.0-or-later
#include "blas.h"
#include "fermi.h"
#include "gx.h"
extern int kernel(const G *, const double *, const double *, double *);
static _Thread_local const double *specbar;
static _Thread_local double *thermal;
static _Thread_local int ready;
void gx_batch_thermal(int m) {
  free(thermal);
  thermal = m ? malloc(2ull * m * m * sizeof(double)) : NULL;
  ready = 0;
}
void gx_block(const double *x) { specbar = x; }
static double dot(int l, const double *x, const double *y) {
  double s = 0;
  for (int i = 0; i < l; i++)
    s += x[i] * y[i];
  return s;
}
static void sandwich(int m, const double *C, double *x, double *y, double *w) {
  mmul(m, 0, 0, C, x, w, 0);
  mmul(m, 0, 1, w, C, y, 0);
}
// Return symmetric F,S cotangents of a bare eigensystem or of a density
// functional.
static int bare(int m, double k, const double *C, const double *e,
                const double *n, const double *bc, const double *be,
                const double *bn, const double *bp, double *f, double *s,
                double *tmp) {
  int l = m * m;
  double *u = tmp + l, *v = u + l, *w = v + l;
  if (bp) {
    mmul(m, 1, 0, C, bp, w, 0);
    mmul(m, 0, 0, w, C, tmp, 0);
  } else if (bc)
    mmul(m, 1, 0, C, bc, tmp, 0);
  else
    memset(tmp, 0, l * sizeof(double));
  double sum = 0, a = 0, mu = chemical(m, e, n, k);
  for (int i = 0; i < m; i++) {
    double wi = -k * gx_fermi_div(e[i], e[i], mu, k);
    sum += wi;
    a += wi * (bp ? tmp[i * m + i] : (bn ? bn[i] : 0));
  }
  if (sum > 0)
    a /= sum;
  for (int i = 0; i < m; i++)
    for (int j = i; j < m; j++) {
      int ij = i * m + j, ji = j * m + i;
      double x = tmp[ij], y = tmp[ji], b;
      if (bp) {
        x = y = 0.5 * (x + y);
        x *= 2 * n[j];
        y *= 2 * n[i];
      }
      if (i == j) {
        double wi = -k * gx_fermi_div(e[i], e[i], mu, k);
        b = (be ? be[i] : 0) - wi * ((bp ? tmp[ij] : (bn ? bn[i] : 0)) - a) / k;
      } else if (bp) {
        b = .5 * (tmp[ij] + tmp[ji]) *
            (ready ? -thermal[ij] * thermal[ij]
                   : gx_fermi_div(e[i], e[j], mu, k));
      } else if (fabs(e[j] - e[i]) < 1e-10) {
        if (!bp && (fabs(x - y) > 1e-8 ||
                    (!specbar && ((be && fabs(be[i] - be[j]) > 1e-8) ||
                                  (bn && fabs(bn[i] - bn[j]) > 1e-8)))))
          return 4;
        b = (specbar ? specbar[ij] : 0);
      } else
        b = .5 * (x - y) / (e[j] - e[i]);
      u[ij] = u[ji] = b;
      v[ij] = v[ji] = -.5 * (e[i] + e[j]) * b - .25 * (x + y);
    }
  sandwich(m, C, u, f, w);
  if (s)
    sandwich(m, C, v, s, w);
  return 0;
}
extern void dsyevd_(char *, char *, int *, double *, int *, double *, double *,
                    int *, int *, int *, int *);
/* In the MO frame, diagonal response is a constrained covariance.
   Its principal square root acts on diagonal entries only. */
int gx_chi_sqrt(int m, const double *e, double mu, double k, double *off,
                double *diag) {
  int l = m * m, lw = 2 * l + 6 * m + 1, li = 5 * m + 3, iw[li], rc;
  double *buf = calloc(2 * l + lw + m, sizeof(double));
  if (!buf)
    return 3;
  double *a = buf, *v = a + l, *w = v + l, *work = w + m, sum = 0;
  int id[m], h = 0;
  memset(diag, 0, l * sizeof(double));
  rc = 0;
  for (int i = 0; i < m; i++) {
    double wi = -gx_fermi_div(e[i], e[i], mu, k);
    if (k * wi > 1e-30) {
      id[h] = i;
      w[h++] = wi;
      sum += wi;
    }
    for (int j = i; j < m; j++)
      off[j * m + i] = off[i * m + j] =
          i == j ? 0 : sqrt(-gx_fermi_div(e[i], e[j], mu, k));
  }
  if (h > 1) {
    for (int i = 0; i < h; i++)
      for (int j = 0; j < h; j++)
        a[i * h + j] = (i == j ? w[i] : 0) - w[i] * w[j] / sum;
    dsyevd_("V", "U", &h, a, &h, w, work, &lw, iw, &li, &rc);
    if (!rc) {
      for (int i = 0; i < h; i++)
        for (int j = 0; j < h; j++)
          v[i * h + j] = a[i * h + j] * sqrt(fmax(w[i], 0));
      mmul(h, 1, 0, a, v, work, 0);
      for (int i = 0; i < h; i++)
        for (int j = 0; j < h; j++)
          diag[id[i] * m + id[j]] = work[i * h + j];
    }
  }
  free(buf);
  return rc;
}
static void root(int m, const double *off, const double *diag, const double *x,
                 double *y) {
  for (int i = 0; i < m; i++) {
    double z = 0;
    for (int j = 0; j < m; j++) {
      z += diag[i * m + j] * x[j * m + j];
      y[i * m + j] = .5 * off[i * m + j] * (x[i * m + j] + x[j * m + i]);
    }
    y[i * m + i] = z;
  }
}
static void bt(int m, const double *C, const double *off, const double *diag,
               const double *x, double *y, double *t) {
  mmul(m, 1, 0, C, x, t, 0);
  mmul(m, 0, 0, t, C, t + m * m, 0);
  root(m, off, diag, t + m * m, y);
}
static void B(int m, const double *C, const double *off, const double *diag,
              const double *x, double *y, double *t) {
  root(m, off, diag, x, t);
  sandwich(m, C, t, y, t + m * m);
}
_Thread_local int gx_geometry;
void gx_geometry_mode(int mode){gx_geometry=mode;}
static int cgsolve(const G *g, double temp, const double *C, const double *e,
                   const double *n, const double *bc, const double *be,
                   const double *bn, double *bf, double *bs, double *stats) {
  int m = g->m, l = m * m, rc = 5;
  double k = temp * 3.166808578545117e-6;
  if (!(k > 0))
    return 2;
  double *p = calloc(15 * l, sizeof(double));
  if (!p)
    return 3;
  double *b = p + l, *tmp = b + l, *dk = tmp + 4 * l, *u = dk + l, *v = u + l,
         *off = v + l, *diag = off + l, *r = diag + l, *y = r + l, *d = y + l,
         *ad = d + l;
  for (int i = 0; i < l; i++)
    tmp[i] = C[i] * n[i % m];
  mmul(m, 0, 1, tmp, C, p, 0);
  rc = bare(m, k, C, e, n, bc, be, bn, NULL, b, bs, tmp);
  if (rc)
    goto end;
  if (thermal) {
    off = thermal;
    diag = thermal + l;
  }
  if (!ready) {
    rc = gx_chi_sqrt(m, e, chemical(m, e, n, k), k, off, diag);
    if (rc)
      goto end;
    if (thermal)
      ready = 1;
  }
  stats[2] = INFINITY;
  for (int i = 1; i < m; i++)
    stats[2] = fmin(stats[2], e[i] - e[i - 1]);
  rc = 5;
  /* bf=b-B y; (I+B^T K B)y=B^T K b. No inverse susceptibility. */
  if (kernel(g, p, b, dk))
    goto end;
  bt(m, C, off, diag, dk, r, tmp);
  memcpy(d, r, l * sizeof(double));
  double rr = dot(l, r, r), tol = 3e-14 * fmax(1, sqrt(dot(l, b, b)));
  for (int j = 0; j < 144 && sqrt(rr) > tol; j++) {
    B(m, C, off, diag, d, u, tmp);
    if (kernel(g, p, u, dk))
      goto end;
    bt(m, C, off, diag, dk, ad, tmp);
    for (int i = 0; i < l; i++)
      ad[i] += d[i];
    double den = dot(l, d, ad);
    stats[0] = j + 1;
    if (!(den > 1e-12 * dot(l, d, d))) {
      rc = 6;
      stats[3] = den;
      goto end;
    }
    double step = rr / den;
    for (int i = 0; i < l; i++) {
      y[i] += step * d[i];
      r[i] -= step * ad[i];
    }
    double next = dot(l, r, r);
    for (int i = 0; i < l; i++)
      d[i] = r[i] + (next / rr) * d[i];
    rr = next;
  }
  B(m, C, off, diag, y, bf, tmp);
  for (int i = 0; i < l; i++)
    bf[i] = b[i] - bf[i];
  if (kernel(g, p, bf, dk))
    goto end;
  bare(m, k, C, e, n, NULL, NULL, NULL, dk, u, v, tmp);
  for (int i = 0; i < l; i++) {
    r[i] = b[i] + u[i] - bf[i];
    bs[i] += v[i];
  }
  stats[1] = sqrt(dot(l, r, r));
  if (stats[1] < (gx_geometry ? 1e-9 * sqrt(dot(l,b,b)) : tol * 10) || stats[1]==0)
    rc = 0;
end:
  free(p);
  return rc;
}

#define R 24
static int gmres(const G *g, double temp, const double *C, const double *e,
                 const double *n, const double *bc, const double *be,
                 const double *bn, double *bf, double *bs, double *stats) {
  const int m = g->m, l = m * m;
  double k = temp * 3.166808578545117e-6;
  if (k <= 0)
    return 2;
  double *p = calloc((size_t)(R + 36) * l, sizeof(double));
  if (!p)
    return 3;
  double *b = p + l, *tmp = b + l, *dk = tmp + 4 * l, *u = dk + l, *v = u + l,
         *q = v + l;
  for (int i = 0; i < l; i++)
    tmp[i] = C[i] * n[i % m];
  mmul(m, 0, 1, tmp, C, p, 0);
  int rc = bare(m, k, C, e, n, bc, be, bn, NULL, b, bs, tmp);
  if (rc)
    goto end;
  memset(bf, 0, l * sizeof(double));
  stats[2] = 1e9;
  for (int i = 1; i < m; i++)
    stats[2] = fmin(stats[2], e[i] - e[i - 1]);
  rc = 5;
  double tol = 1e-13 * fmax(1, sqrt(dot(l, b, b)));
  int cycles=gx_geometry?24:6;
  if(gx_geometry) tol=1e-9*sqrt(dot(l,b,b));
  for (int cycle = 0; cycle <= cycles; cycle++) {
    double H[R + 1][R] = {{0}}, c[R], s[R], r[R + 1] = {0};
    if (cycle) {
      if (kernel(g, p, bf, dk))
        goto end;
      bare(m, k, C, e, n, NULL, NULL, NULL, dk, u, v, tmp);
    }
    for (int i = 0; i < l; i++)
      q[i] = b[i] + u[i] - bf[i];
    stats[1] = r[0] = sqrt(dot(l, q, q));
    if (r[0] < tol || r[0]==0) {
      for (int i = 0; i < l; i++)
        bs[i] += v[i];
      rc = 0;
      break;
    }
    if (cycle == cycles)
      break;
    for (int i = 0; i < l; i++)
      q[i] /= r[0];
    int j = 0;
    for (; j < R;) {
      double *x = q + j * l, *y = x + l;
      stats[0]++;
      if (kernel(g, p, x, dk))
        goto end;
      bare(m, k, C, e, n, NULL, NULL, NULL, dk, u, NULL, tmp);
      for (int i = 0; i < l; i++)
        y[i] = x[i] - u[i];
      for (int a = 0; a <= j; a++) {
        double *h = q + a * l, z = dot(l, h, y);
        H[a][j] = z;
        for (int i = 0; i < l; i++)
          y[i] -= z * h[i];
      }
      double d = H[j + 1][j] = sqrt(dot(l, y, y));
      if (d > 0)
        for (int i = 0; i < l; i++)
          y[i] /= d;
      for (int a = 0; a < j; a++) {
        double x0 = H[a][j], y0 = H[a + 1][j];
        H[a][j] = c[a] * x0 + s[a] * y0;
        H[a + 1][j] = c[a] * y0 - s[a] * x0;
      }
      double t = hypot(H[j][j], d);
      if (!(t > 0))
        goto end;
      c[j] = H[j][j] / t;
      s[j] = d / t;
      H[j][j] = t;
      r[j + 1] = -s[j] * r[j];
      r[j] *= c[j];
      j++;
      if (fabs(r[j]) < tol || d == 0)
        break;
    }
    for (int a = j - 1; a >= 0; a--) {
      for (int h = a + 1; h < j; h++)
        r[a] -= H[a][h] * r[h];
      r[a] /= H[a][a];
      for (int i = 0; i < l; i++)
        bf[i] += r[a] * q[a * l + i];
    }
  }
end:
  free(p);
  return rc;
}

static _Thread_local int force_gmres;
static _Thread_local double *probe;
void gx_solution(double *p) { probe = p; }
void gx_solver_mode(int mode) { force_gmres = mode; }
int zsolve(const G *g, double temp, const double *C, const double *e,
           const double *n, const double *bc, const double *be,
           const double *bn, double *bf, double *bs, double *stats) {
  int rc =
      force_gmres ? 6 : cgsolve(g, temp, C, e, n, bc, be, bn, bf, bs, stats);
  if (rc == 6 || rc == 5) {
    stats[0] = 0;
    stats[3] = -1;
    rc = gmres(g, temp, C, e, n, bc, be, bn, bf, bs, stats);
  }
  if (!rc && probe) {
    memcpy(probe, bf, sizeof(double) * g->m * g->m);
    probe += g->m * g->m;
  }
  return rc;
}

/* Density functional pullback probe. Both operators are in the AO frame. */
int gx_theta(int m, double kt, const double *C, const double *e,
             const double *n, const double *p, double *f, double *s) {
  if (m < 1 || m > 4096 || !(kt > 0) || !C || !e || !n || !p || !f || !s)
    return -1;
  double *t = malloc(sizeof(double) * 4 * m * m);
  if (!t)
    return -2;
  int rc = bare(m, kt, C, e, n, NULL, NULL, NULL, p, f, s, t);
  free(t);
  return rc;
}
#include "blockcg.h"
