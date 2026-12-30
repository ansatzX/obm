// SPDX-License-Identifier: LGPL-3.0-or-later
/* In the reverse call g already contains the forward q and CN values.
   The capacitance system is symmetric, so solve A^T lambda = bar_q. */
static double deriv_count(double r, double radius, double steep) {
  double t = (r - radius) * steep;
  return -steep * exp(-t * t) / sqrt(PI);
}
static int charge_pull(const G *g, double *A, const double *C, const double *x,
                       const double *width, const double *hdiag,
                       const double *bco, const double *bcn, const double *bq,
                       double *grad) {
  int n = g->n, m = n + 1;
  double *lam = calloc(5 * m, sizeof(double));
  if (!lam)
    return 1;
  double *bc = lam + m, *bx = bc + m, *bw = bx + m, *be = bw + m;
  if (bq)
    memcpy(lam, bq, n * sizeof(double));
  for (int t = 0; t < g->s; t++) {
    int i = g->atom[t];
    const El *E = elem + g->z[i];
    const Sh *h = &SHELL(g, t);
    double q = g->q[i], b = g->bc[i];
    for (int mode = 0; mode < 2; mode++) {
      double a = E->kq * (mode ? E->kq_h0_scale : 1),
             u = E->k1 * (mode ? E->k1_h0_scale : 1),
             v = E->k2 * (mode ? E->k2_h0_scale : 1),
             z = E->k3 * (mode ? E->k3_h0_scale : 1);
      double f = a * q - u * q * q + v * fcn(b) + z * q * b;
      const double *bar = bco + mode * g->s * 9 + 9 * t;
      double raw[9], s = 0, ds = 0, br = 0, bd = 0;
      for (int j = 0; j < h->ng; j++) {
        raw[j] = h->co[j] + h->env[j] * f;
        br += bar[j] * raw[j];
        bd += bar[j] * h->env[j];
      }
      for (int j = 0; j < h->ng; j++)
        for (int k = 0; k < h->ng; k++) {
          double z = primitive_overlap(h->l, h->exp[j], h->exp[k]) * raw[k];
          s += raw[j] * z;
          ds += h->env[j] * z;
        }
      double bf = (bd - br * ds / s) / sqrt(s);
      lam[i] += bf * (a - 2 * u * q + z * b);
      bc[i] += bf * (.5 * v / sqrt(b + 1e-12) + z * q);
    }
  }
  if (solve_dense(A, lam, m)) {
    free(lam);
    return 1;
  }
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++)
      bx[i] += C[i * m + j] * lam[j];
    bw[i] =
        lam[i] * g->q[i] * C[i * m + i] * sqrt(2 / PI) / (width[i] * width[i]);
  }
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++) {
      double r = dist(g->x, i, j), u = 1 / sqrt(sqr(width[i]) + sqr(width[j])),
             y = r * u;
      double b = (lam[i] * g->q[j] + lam[j] * g->q[i]) * C[i * m + j] * 2 /
                 sqrt(PI) * exp(-y * y) * u * u * u;
      bw[i] += b * width[i];
      bw[j] += b * width[j];
    }
  for (int i = 0; i < n; i++) {
    int a = g->z[i] - 1;
    be[i] = bx[i] * EEQBC_KCNCHI[a] - bw[i] * EEQBC_RAD[a] * EEQ_KCNRAD /
                                          pow(EEQBC_AVG_CN[a], EEQ_NORM_EXP);
  }
  for (int i = 0; i < n; i++)
    for (int j = 0; j < i; j++) {
      int a = g->z[i] - 1, b = g->z[j] - 1;
      double r = dist(g->x, i, j);
      if (r == 0)
        continue;
      double u = 1 / sqrt(sqr(width[i]) + sqr(width[j])), y = r * u,
             gij = erf(y) / r;
      double rv =
          .5 * vd(a + 1, b + 1) * (EEQBC_RVDW_SCALE[a] + EEQBC_RVDW_SCALE[b]);
      double cbar = (lam[i] - lam[j]) * (x[i] - x[j]) -
                    lam[i] * g->q[i] * hdiag[i] - lam[j] * g->q[j] * hdiag[j] +
                    (lam[i] * g->q[j] + lam[j] * g->q[i]) * gij;
      double dr = cbar * sqrt(EEQBC_CAP[a] * EEQBC_CAP[b]) *
                      deriv_count(r, rv, EEQ_KBC / rv) -
                  (lam[i] * g->q[j] + lam[j] * g->q[i]) * C[i * m + j] *
                      (2 * u / sqrt(PI) * exp(-y * y) - gij) / r;
      if (r <= CN_CUTOFF) {
        double z = EEQBC_COV_RADII[a] + EEQBC_COV_RADII[b];
        if (z > 0)
          dr += (be[i] + be[j] +
                 (bx[i] * EEQBC_KQCHI[a] - bx[j] * EEQBC_KQCHI[b]) *
                     (PAULING_EN[b] - PAULING_EN[a]) / EEQ_EN_NORM) *
                deriv_count(r, z, EEQ_KCN / pow(z, EEQ_NORM_EXP));
        z = elem[a + 1].cn_rcov + elem[b + 1].cn_rcov;
        if (z > 0 && r * r >= DBL_EPSILON)
          dr += (bcn[i] + bcn[j]) * deriv_count(r, z, GXTB_CN_EXP / z);
        z = RCOV_BASIS_CN[a] + RCOV_BASIS_CN[b];
        if (z > 0 && r * r >= DBL_EPSILON)
          dr += (bc[i] + bc[j]) * deriv_count(r, z, BASIS_CN_EXP / z);
      }
      for (int k = 0; k < 3; k++) {
        double v = dr * (g->x[3 * i + k] - g->x[3 * j + k]) / r;
        grad[3 * i + k] += v;
        grad[3 * j + k] -= v;
      }
    }
  free(lam);
  return 0;
}
