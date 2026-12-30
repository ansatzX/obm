// SPDX-License-Identifier: LGPL-3.0-or-later
#include "gx.h"
#include "libgxtb.h"
#include <float.h>

#include "d4.inc"

#include "../hessian/jet.h"

#include "../hessian/fixed.inc"
extern void release_response(void);
extern int kernel(const G *, const double *, const double *, double *);

static int susceptibility(jet_G *h, const double *x, const double *p,
                          double *out) {
  int m = h->m, n = h->n, l = m * m, s = h->s;
  double *buf = calloc(12ull * l + 3 * n + 18 * s, sizeof(double));
  if (!buf)
    return -2;
  double *v = buf + 3 * n + 18 * s, *d = v + 11 * l;
  G g = {n,           m,
         s,           h->z,
         x,           h->atom,
         h->loc,      h->ao,
         h->shell,    buf,
         buf + n,     buf + 2 * n,
         buf + 3 * n, buf + 3 * n + 9 * s,
         v,           v + l,
         v + 4 * l,   v + 10 * l};
  for (int i = 0; i < 3 * n + 18 * s + 11 * l; i++)
    buf[i] = h->q[i].v;
  release_response();
  int status = 0;
  for (int i = 0; i < m && !status; i++)
    for (int j = 0; j <= i; j++) {
      d[i * m + j] = d[j * m + i] = 1;
      status = kernel(&g, p, d, out);
      if (status)
        break;
      d[i * m + j] = d[j * m + i] = 0;
      out += l;
    }
  release_response();
  free(buf);
  return status;
}
static J seed(double v, const double *a, const double *b, int i) {
  return (J){v, a ? a[i] : 0, b ? b[i] : 0, 0};
}
int gx_mixed(int n, const int *z, int m, const double *x, const double *p,
             const double *xa, const double *xb, const double *pa,
             const double *pb, double *out, double *response) {
  int dims[3];
  if (!x || !p || !out || gx_size(n, z, dims) || m != dims[1] || m > 500)
    return -1;
  int s = dims[0], l = m * m, rc = -2;
  int *a = calloc(3 * s + 1 + m, sizeof(int));
  J *b = calloc(6 * n + 18 * s + 13 * l, sizeof(J));
  if (!a || !b)
    goto done;
  J *v = b + 3 * n + 18 * s, *den = v + 11 * l, *f = den + l, *r = f + l;
  jet_G g = {n,
             m,
             s,
             z,
             r,
             a,
             a + s,
             a + 2 * s,
             a + 3 * s + 1,
             b,
             b + n,
             b + 2 * n,
             b + 3 * n,
             b + 3 * n + 9 * s,
             v,
             v + l,
             v + 4 * l,
             v + 10 * l};
  for (int i = 0, t = 0, k = 0; i < n; i++)
    for (int j = 0; j < elem[z[i]].ns; j++, t++) {
      g.atom[t] = i;
      g.loc[t] = j;
      g.ao[t] = k;
      for (int h = 0; h < 2 * elem[z[i]].sh[j].l + 1; h++)
        g.shell[k++] = t;
    }
  g.ao[s] = m;
  for (int i = 0; i < 3 * n; i++)
    r[i] = seed(x[i], xa, xb, i);
  for (int i = 0; i < l; i++)
    den[i] = seed(p[i], pa, pb, i);
  if (jet_basis(&g, jc(0)) || jet_integrals(&g))
    goto done;
  J e = jet_gx_fixed(&g, den, f, NULL);
  int stride = 2 * l + 1;
  for (int i = 0; i < stride; i++) {
    J t = i < l ? v[i] : i < 2 * l ? f[i - l] : e;
    if (!isfinite(t.v) || !isfinite(t.a) || !isfinite(t.b) || !isfinite(t.ab))
      goto done;
    out[i] = t.v;
    out[stride + i] = t.a;
    out[2 * stride + i] = t.b;
    out[3 * stride + i] = t.ab;
  }
  rc = response ? susceptibility(&g, x, p, response) : 0;
done:
  free(a);
  free(b);
  return rc;
}
