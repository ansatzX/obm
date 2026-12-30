extern int panel_kernel(const G*,const double*,const double*,double*,int);
/* Four-column block CG. Cholesky equilibrates the small Gram systems.
   Rank loss restarts as independent CG. Indefinite curvature uses GMRES. */
static _Thread_local int blocked = 1;
void gx_block_mode(int mode) { blocked = mode; }
static void gram4(int l, const double *a, const double *b, double *x) {
  cblas_dgemm(101, 111, 112, 4, 4, l, 1, a, l, b, l, 0, x, 4);
}
static int chol4(const double *a, const double *b, double *x) {
  double t[16] = {0}, scale[4];
  for (int i = 0; i < 4; i++) {
    if (!(a[5 * i] > 0))
      return 1;
    scale[i] = sqrt(a[5 * i]);
  }
  for (int i = 0; i < 4; i++) {
    for (int j = 0; j <= i; j++) {
      double v = (a[4 * i + j] + a[4 * j + i]) / (2 * scale[i] * scale[j]);
      for (int k = 0; k < j; k++)
        v -= t[4 * i + k] * t[4 * j + k];
      if (i == j) {
        if (!(v > 1e-14))
          return 1;
        t[5 * i] = sqrt(v);
      } else
        t[4 * i + j] = v / t[5 * j];
    }
  }
  for (int j = 0; j < 4; j++) {
    for (int i = 0; i < 4; i++) {
      double u = b[4 * i + j] / scale[i];
      for (int k = 0; k < i; k++)
        u -= t[4 * i + k] * x[4 * k + j];
      x[4 * i + j] = u / t[5 * i];
    }
    for (int i = 3; i >= 0; i--) {
      double u = x[4 * i + j];
      for (int k = i + 1; k < 4; k++)
        u -= t[4 * k + i] * x[4 * k + j];
      x[4 * i + j] = u / t[5 * i];
    }
    for (int i = 0; i < 4; i++)
      x[4 * i + j] /= scale[i];
  }
  return 0;
}
static void ax4(int l, double sign, const double *a, const double *b,
                double *y) {
  cblas_dgemm(101, 112, 111, 4, l, 4, sign, a, 4, b, l, 1, y, l);
}
int gx_four(const G *g, double temp, const double *C, const double *e,
            const double *n, const double *bc, const double *be,
            const double *bn, const double *transport, const double *blocks,
            double *bf, double *bs, double *stats) {
  int m = g->m, l = m * m, rc = 5;
  double k = temp * 3.166808578545117e-6;
  if (!blocked || force_gmres || !thermal || !(k > 0))
    return 5;
  double *p = calloc(41ull * l, sizeof(double));
  if (!p)
    return 3;
  double *b = p + l, *r = b + 4 * l, *y = r + 4 * l, *d = y + 4 * l,
         *ad = d + 4 * l, *tmp = ad + 4 * l, *dk = tmp + 4 * l, *u = dk + l,
         *v = u + l;
  double *off = thermal, *diag = off + l;
  double H[16], a[16], G0[16], G1[16], tol[4], gap = INFINITY;
  for (int i = 1; i < m; i++)
    gap = fmin(gap, e[i] - e[i - 1]);
  for (int i = 0; i < l; i++)
    tmp[i] = C[i] * n[i % m];
  mmul(m, 0, 1, tmp, C, p, 0);
  if (gx_chi_sqrt(m, e, chemical(m, e, n, k), k, off, diag))
    goto end;
  ready = 1;
  for (int h = 0; h < 4; h++) {
    gx_block(blocks && h < 3 ? blocks + h * l : NULL);
    int err = bare(m, k, C, e, n, h < 3 ? bc + h * l : transport,
                   h < 3 ? be + h * m : NULL, h < 3 ? bn + h * m : NULL, NULL,
                   b + h * l, bs + h * l, tmp);
    gx_block(NULL);
    if (err) {
      rc = err;
      goto end;
    }
    tol[h] = 3e-14 * fmax(1, sqrt(dot(l, b + h * l, b + h * l)));
    if (kernel(g, p, b + h * l, dk))
      goto end;
    bt(m, C, off, diag, dk, r + h * l, tmp);
  }
  memcpy(d, r, 4 * l * sizeof(double));
  gram4(l, r, r, G0);
  for (int j = 0; j < 72; j++) {
    double *panel=v+l,*mid=panel+4*l,*rot=mid+4*l;
    for(int h=0;h<4;h++)root(m,off,diag,d+h*l,panel+h*l);
    wide(m,4,1,panel,C,mid);
    flip_panel(m,4,mid,rot);
    wide(m,4,1,rot,C,panel);
    if(panel_kernel(g,p,panel,rot,4))goto end;
    wide(m,4,0,rot,C,mid);
    flip_panel(m,4,mid,panel);
    wide(m,4,0,panel,C,rot);
    for(int h=0;h<4;h++)root(m,off,diag,rot+h*l,ad+h*l);
    for (int i = 0; i < 4 * l; i++)
      ad[i] += d[i];
    gram4(l, d, ad, H);
    for (int h = 0; h < 4; h++)
      if (H[5 * h] <= 1e-12 * dot(l, d + h * l, d + h * l)) {
        rc = 6;
        goto end;
      }
    if (chol4(H, G0, a))
      goto end;
    ax4(l, 1, a, d, y);
    ax4(l, -1, a, ad, r);
    gram4(l, r, r, G1);
    int ok = 1;
    for (int h = 0; h < 4; h++) {
      stats[4 * h] = j + 1;
      if (G1[5 * h] > tol[h] * tol[h])
        ok = 0;
    }
    if (ok)
      break;
    if (chol4(G0, G1, a))
      goto end;
    memcpy(ad, r, 4 * l * sizeof(double));
    ax4(l, 1, a, d, ad);
    double *z = d;
    d = ad;
    ad = z;
    memcpy(G0, G1, sizeof G0);
  }
  for (int h = 0; h < 4; h++) {
    int o = h * l;
    B(m, C, off, diag, y + o, bf + o, tmp);
    for (int i = 0; i < l; i++)
      bf[o + i] = b[o + i] - bf[o + i];
    if (kernel(g, p, bf + o, dk))
      goto end;
    bare(m, k, C, e, n, NULL, NULL, NULL, dk, u, v, tmp);
    for (int i = 0; i < l; i++) {
      r[i] = b[o + i] + u[i] - bf[o + i];
      bs[o + i] += v[i];
    }
    stats[4 * h + 2] = gap;
    stats[4 * h + 3] = 1;
    stats[4 * h + 1] = sqrt(dot(l, r, r));
    if (!(stats[4 * h + 1] < tol[h] * 10))
      goto end;
  }
  if (probe)
    memcpy(probe, bf, 4 * l * sizeof(double));
  rc = 0;
end:
  free(p);
  return rc;
}
