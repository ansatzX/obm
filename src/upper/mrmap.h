// Full normal-ordered MO mapping. Included after obm_reverse's helpers.
int obm_mr_map(int n, int na, int core, int t, const int *f, const double *r,
                const double *g, const double *S, const double *C,
                const double *eps, const double *occ, const double *V,
                double *ec, double *F0, double *P, double *R, double *dm,
                double *pair, double *gs, double *gc, double *ge, double *go,
                double *gr, double delta) {

  if (n < 6 || core < 0 || core + 6 > n || na < 1 || na > n)
    return -1;
  double tr[na], tt[na];
  int m = n * n, rc = 0, nt = 0;
  for (int u = 0; u < na; u++) {
    int z = f[u + 1] - f[u];
    if (z <= 0 || z > 16)
      return -2;
    nt += z * z;
  }
  if (nt != t || f[na] != n || f[0])
    return -2;
  Block *blocks0 = calloc(na, sizeof(Block));
  double *buf = calloc(18 * m + 10 * n + 1, sizeof(double));
  if (!blocks0 || !buf) {
    free(buf);
    free(blocks0);
    return -3;
  }
  double *vec = buf, *X = vec + m, *D = X + m, *H = D + m, *Y = H + m,
         *T = Y + m, *F = T + m, *Z = F + m, *B = Z + m, *metric = B + m,
         *G = metric + m, *W = G + m, *tmp = W + 3 * m + 6 * n + 1,
         *w = tmp + m, *p = w + n, *L = p + n;
  extern double gx_param_ax(void);
  double ax = gx_param_ax(), a = -.5 * (1 + ax), b = .5 * ax, d = .5 * ax,
         e = .25 - .5 * ax;
  rc = blocks(n, na, f, S, blocks0);
  if (rc)
    goto done;
  sandwich(n, na, f, blocks0, S, W, metric);
  rc = spectrum(n, metric, vec, w, W);
  if (rc)
    goto done;
  left(n, na, f, blocks0, 0, C, W);
  mm(NN, NN, n, n, n, 1, vec, W, 0, B);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      W[i * n + j] = w[i] * B[i * n + j];
  mm(TR, NN, n, n, n, 1, vec, W, 0, X);
  obm_gamma(na, r, g, -1, G, NULL);
  for (int i = 0; i < n; i++)
    p[i] = occ[i] - (i < core ? 2 : 0);
  for (int i = 0; i < m; i++)
    W[i] = X[i] * p[i % n];
  mm(NN, TR, n, n, n, 1, W, X, 0, D);
  jk(n, na, f, V, G, D, a, b, H);
  jk(n, na, f, V, G, D, d, e, Y);
  if (!dm) {
    if (pair) {
      memcpy(pair, X, m * sizeof(double));
      memcpy(pair + m, G, na * na * sizeof(double));
    }
    for (int i = 0; i < n; i++)
      *ec -= p[i] * eps[i];
    for (int i = 0; i < m; i++)
      *ec += D[i] * Y[i];
    mm(NN, NN, n, n, n, 1, H, X, 0, tmp);
    mm(TR, NN, n, n, n, 1, X, tmp, 0, F0);
    for (int i = 0; i < n; i++)
      F0[i * n + i] += eps[i];
    const double *U = V;
    for (int u = 0, l = 0; u < na; u++) {
      int z = f[u + 1] - f[u], zz = z * z;
      for (int i = f[u]; i < f[u + 1]; i++)
        for (int j = f[u]; j < f[u + 1]; j++)
          for (int k = 0; k < n; k++)
            for (int h = 0; h < n; h++)
              P[(k * n + h) * t + l + (i - f[u]) * z + j - f[u]] =
                  X[i * n + k] * X[j * n + h];
      cblas_dgemm(101, 111, 111, m, zz, zz, 1, P + l, t, U, zz, 0, R + l, t);
      U += zz * zz;
      l += zz;
    }
    for (int k = 0; k < m; k++) {
      double q[na];
      for (int u = 0, l = 0; u < na; u++) {
        int z = f[u + 1] - f[u];
        q[u] = 0;
        for (int i = 0; i < z; i++)
          q[u] += P[k * t + l + i * (z + 1)];
        l += z * z;
      }
      for (int u = 0, l = 0; u < na; u++) {
        int z = f[u + 1] - f[u];
        double v = 0;
        for (int j = 0; j < na; j++)
          v += G[u * na + j] * q[j];
        for (int i = 0; i < z; i++)
          R[k * t + l + i * (z + 1)] += v;
        l += z * z;
      }
    }
    goto done;
  }
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      L[i * n + j] = .5 * (dm[i * n + j] + dm[j * n + i]);
  mm(NN, NN, n, n, n, 1, X, L, 0, tmp);
  mm(NN, TR, n, n, n, 1, tmp, X, 0, T);
  mm(NN, NN, n, n, n, 2, H, tmp, 0, W);
  for (int u = 0, l = 0; u < na; u++)
    for (int i = f[u]; i < f[u + 1]; i++)
      for (int j = f[u]; j < f[u + 1]; j++, l++)
        for (int k = 0; k < n; k++)
          for (int h = 0; h < n; h++) {
            double v = pair[(k * n + h) * t + l];
            W[i * n + k] += v * X[j * n + h];
            W[j * n + h] += v * X[i * n + k];
          }
  memset(gr, 0, 3 * na * sizeof(double));
  double *dg = buf + 16 * m + 10 * n + 1;
  for (int u = 0; u < na; u++) {
    tr[u] = tt[u] = 0;
    for (int i = f[u]; i < f[u + 1]; i++) {
      tr[u] += D[i * n + i];
      tt[u] += T[i * n + i];
    }
  }
  for (int k = 0; k < m; k++) {
    double q[na], v[na];
    for (int u = 0, l = 0; u < na; u++) {
      int z = f[u + 1] - f[u];
      q[u] = v[u] = 0;
      for (int i = 0; i < z; i++) {
        q[u] += P[k * t + l + i * (z + 1)];
        v[u] += pair[(m + k) * t + l + i * (z + 1)];
      }
      l += z * z;
    }
    for (int u = 0; u < na; u++)
      for (int j = 0; j < u; j++)
        dg[u * na + j] += .5 * (q[u] * v[j] + q[j] * v[u]);
  }
  for (int u = 0; u < na; u++)
    for (int j = 0; j < u; j++) {
      double val = dg[u * na + j] + a * (tt[u] * tr[j] + tr[u] * tt[j]) +
                   2 * d * delta * tr[u] * tr[j];
      for (int i = f[u]; i < f[u + 1]; i++)
        for (int k = f[j]; k < f[j + 1]; k++) {
          int l = i * n + k;
          val += 2 * D[l] * (b * T[l] + e * delta * D[l]);
        }
      double y = G[u * na + j];
      val *= -y * y * y;
      for (int l = 0; l < 3; l++) {
        double x = val * (r[3 * u + l] - r[3 * j + l]);
        gr[3 * u + l] += x;
        gr[3 * j + l] -= x;
      }
    }
  jk(n, na, f, V, G, T, a, b, F);
  for (int i = 0; i < m; i++)
    F[i] += 2 * delta * Y[i];
  mm(NN, NN, n, n, n, 1, F, X, 0, Z);
  for (int i = 0; i < n; i++) {
    go[i] = -delta * eps[i];
    ge[i] = L[i * n + i] - delta * p[i];
  }
  for (int i = 0; i < m; i++) {
    go[i % n] += X[i] * Z[i];
    Z[i] = 2 * p[i % n] * Z[i] + W[i];
  }
  /* Z = adjoint of X. Transform once, reuse for both pullbacks. */
  mm(NN, NN, n, n, n, 1, vec, Z, 0, W);
  mm(NN, TR, n, n, n, 1, W, B, 0, F);
  for (int i = 0; i < n; i++)
    for (int j = 0; j <= i; j++) {
      double x = .5 * (F[i * n + j] + F[j * n + i]) / (w[i] + w[j]);
      F[i * n + j] = F[j * n + i] = x;
    }
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      W[i * n + j] *= w[i];
  mm(TR, NN, n, n, n, 1, vec, W, 0, gc);
  mm(TR, NN, n, n, n, 1, vec, F, 0, W);
  mm(NN, NN, n, n, n, 1, W, vec, 0, F);
  sandwich(n, na, f, blocks0, F, W, gs);
  left(n, na, f, blocks0, 1, F, W);
  atomic_pull(n, na, f, blocks0, C, gc, metric, W, gs);
  left(n, na, f, blocks0, 0, gc, W);
  memcpy(gc, W, m * sizeof(double));
done:
  free(buf);
  free(blocks0);
  return rc;
}
