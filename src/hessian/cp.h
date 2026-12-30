// SPDX-License-Identifier: LGPL-3.0-or-later
static void complement(int n, const double *roots, double *v) {
  for (int j = 0; j < 2; j++) {
    const double *q = roots + j * n;
    double a = dot(n, q, v);
    for (int i = 0; i < n; i++)
      v[i] -= q[i] * a;
  }
}
int obm_mr_cp(Model *M, int root, const double *energy, const double *roots,
              int nrhs, const double *rhs, double *response, double *residual) {
  if (!M || !M->fast || !energy || !roots || !rhs || !response || !residual ||
      nrhs < 1 || root < 0 || root > 1 || !(energy[1] - energy[0] > 1e-10))
    return -1;
  int n = M->nd, rc = 0;
  double *r = calloc(5ull * n, sizeof(double));
  if (!r)
    return -2;
  double *p = r + n, *q = p + n, *z = q + n, *diag = z + n;
  for (int i = 0; i < n; i++)
    diag[i] = 1 / fmax(.01, M->diag[i] - energy[root]);
  for (int j = 0; j < nrhs; j++) {
    const double *b = rhs + (size_t)j * n, *other = roots + (1 - root) * n;
    double *x = response + (size_t)j * n;
    memset(x, 0, n * sizeof(double));
    double last = 0;
    for (int step = 0; step < 800; step++) {
      if (!step || dot(n, r, r) < 1e-26 || step % 100 == 0) {
        if (step && apply(M, x, q, NULL, NULL)) {
          rc = 1;
          goto end;
        }
        for (int i = 0; i < n; i++)
          r[i] = b[i] - (step ? q[i] - energy[root] * x[i] : 0);
        complement(n, roots, r);
        residual[j] = sqrt(dot(n, r, r));
        if (residual[j] < 9e-13)
          break;
        last = 0;
      }
      if (step == 799) {
        rc = 2;
        goto end;
      }
      for (int i = 0; i < n; i++)
        z[i] = diag[i] * r[i];
      complement(n, roots, z);
      double now = dot(n, z, r), beta = last ? now / last : 0;
      for (int i = 0; i < n; i++)
        p[i] = z[i] + beta * p[i];
      last = now;
      if (apply(M, p, q, NULL, NULL)) {
        rc = 1;
        goto end;
      }
      for (int i = 0; i < n; i++)
        q[i] -= energy[root] * p[i];
      complement(n, roots, q);
      double d = dot(n, p, q);
      if (!(d > 0)) {
        rc = 3;
        goto end;
      }
      double alpha = now / d;
      for (int i = 0; i < n; i++) {
        x[i] += alpha * p[i];
        r[i] -= alpha * q[i];
      }
    }
    complement(n, roots, x);
    double a = dot(n, other, b) / (energy[1 - root] - energy[root]);
    for (int i = 0; i < n; i++)
      x[i] += a * other[i];
    if (apply(M, x, q, NULL, NULL)) {
      rc = 1;
      goto end;
    }
    double shift = dot(n, b, roots + root * n);
    for (int i = 0; i < n; i++)
      q[i] -= energy[root] * x[i] + b[i] - shift * roots[root * n + i];
    residual[j] = sqrt(dot(n, q, q));
    if (!(residual[j] < 1e-12)) {
      rc = 4;
      goto end;
    }
  }
end:
  free(r);
  return rc;
}

int obm_mr_density(Model *m, const double *root, double *one, double *two) {
  if (!m || !m->fast || !root || !one || !two)
    return -1;
  size_t l = (size_t)m->n * m->n;
  memset(one, 0, l * sizeof(double));
  memset(two, 0, l * l * sizeof(double));
  m->pair_density = two;
  int rc = fast_pull(m, root, root, one, two);
  m->pair_density = NULL;
  return rc;
}
