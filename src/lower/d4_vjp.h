static void d4mix(int a, int b, double cn, double *p, double *dp) {
  double w[7] = {0}, dw[7] = {0}, norm = 0;
  int best = 0;
  for (int j = 0; j < 7; j++) {
    if (!ngw[a][j])
      continue;
    if (cnr[7 * a + j] > cnr[7 * a + best])
      best = j;
    double x = cn - cnr[7 * a + j], t = wf[103 * b + a];
    for (int k = 1; k <= ngw[a][j]; k++) {
      double v = exp(-k * t * x * x);
      w[j] += v;
      dw[j] -= 2 * k * t * x * v;
    }
    norm += w[j];
  }
  for (int l = 0; l < 23; l++) {
    p[l] = dp[l] = 0;
    if (norm < 1e-300) {
      p[l] = pol[a][best][l];
      continue;
    }
    for (int j = 0; j < 7; j++)
      p[l] += w[j] * pol[a][j][l] / norm;
    for (int j = 0; j < 7; j++)
      dp[l] += dw[j] * (pol[a][j][l] - p[l]) / norm;
  }
}
Dual dispdual(const Gdual *g, const Dual *q, Dual *va) {
  int n = g->n;
  Dual *buf = calloc(4 * n * n + 6 * n, sizeof(Dual));
  if (!buf)
    return NAN;
  Dual *r = buf, *b = r + n * n, *bb = b + n * n, *br = bb + n * n,
       *cn = br + n * n, *s = cn + n, *ds = s + n, *s0 = ds + n, *bc = s0 + n;
  for (int i = 0; i < n; i++) {
    int a = g->z[i] - 1;
    Dual t = tanhD(th[a][2] * q[i] + th[a][3]);
    s[i] = th[a][0] + th[a][1] * t;
    ds[i] = th[a][1] * th[a][2] * (1 - mulD(t, t));
    s0[i] = th[a][0] + th[a][1] * tanh(th[a][3]);
    for (int j = 0; j < i; j++) {
      double x = creal(distdual(g->x, i, j)), u = rc[a] + rc[g->z[j] - 1];
      r[i * n + j] = x;
      if (x <= D4_CN_CUTOFF) {
        double h = .5 * (1 + erf(-D4_CN_EXP * (x - u) / u));
        cn[i] += h;
        cn[j] += h;
      }
    }
  }
  Dual e = 0;
  for (int pass = 0; pass < (bx ? 2 : 1); pass++) {
    if (pass)
      for (int i = 0; i < n; i++)
        for (int j = 0; j < i; j++)
          for (int k = 0; k < j; k++) {
            int ids[3] = {i * n + j, i * n + k, j * n + k};
            double h = D4_S9 * creal(b[ids[0]] * b[ids[1]] * b[ids[2]]);
            if (!h)
              continue;
            for (int l = 0; l < 3; l++) {
              int u = ids[l], v = ids[(l + 1) % 3], w = ids[(l + 2) % 3];
              double d = creal(r[u]), x = d * d, y = creal(r[v] * r[v]),
                     z = creal(r[w] * r[w]), a = x + y - z, c = x + z - y,
                     f = y + z - x, t = 3 / (8 * x * y * z);
              bb[u] += h * (1 + t * a * c * f) / creal(b[u]);
              br[u] += h * 2 * d * t * (c * f + a * f - a * c - a * c * f / x);
            }
          }
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++) {
        int u = i * n + j;
        double x = creal(r[u]);
        if (x > D4_CUTOFF)
          continue;
        int a = g->z[i] - 1, c = g->z[j] - 1;
        double p[23], dp[23], l[23], dl[23], k = 0, ki = 0, kj = 0;
        d4mix(a, c, creal(cn[i]), p, dp);
        d4mix(c, a, creal(cn[j]), l, dl);
        for (int f = 0; f < 23; f++) {
          k += p[f] * l[f];
          ki += dp[f] * l[f];
          kj += p[f] * dl[f];
        }
        k *= D4_S6; ki *= D4_S6; kj *= D4_S6;
        double t = -D4_STEEPNESS * (x - D4_A1 * sqrt(3 * rr[a] * rr[c])),
               d = x + D4_A2 * .5 * (1 + erf(t)), den = pow(d, 6),
               v = k / den;
        if (!pass) {
          e -= v * mulD(s[i], s[j]);
          va[i] -= v * mulD(ds[i], s[j]);
          va[j] -= v * mulD(ds[j], s[i]);
          if (x <= D4_ATM_CUTOFF)
            b[u] = sqrt(fabs(creal(v * s0[i] * s0[j])));
        } else {
          Dual bv = -mulD(s[i], s[j]) + (v ? bb[u] * b[u] / (2 * v) : 0);
          bc[i] += bv * ki / den;
          bc[j] += bv * kj / den;
          br[u] -= bv * 6 * v / d *
                   (1 - D4_A2 * D4_STEEPNESS * exp(-t * t) / sqrt(PI));
        }
      }
  }
  if (bx)
    for (int i = 0; i < n; i++)
      for (int j = 0; j < i; j++) {
        double x = creal(r[i * n + j]), u = rc[g->z[i] - 1] + rc[g->z[j] - 1],
               t = D4_CN_EXP * (x - u) / u;
        radial(g, i, j,
               br[i * n + j] -
                   (x <= D4_CN_CUTOFF ? (bc[i] + bc[j]) * D4_CN_EXP / u / sqrt(PI) * exp(-t * t)
                            : 0));
      }
  free(buf);
  return e;
}
