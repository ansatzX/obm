static void dproject(int l, int k, const double n[3], double P[3][7][7]) {
  memset(P, 0, sizeof(double) * 3 * 7 * 7);
  if (l == 0) {

    return;
  }
  if (l == 1) {
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        double v = (i == k) * n[j] + (j == k) * n[i];
        P[0][i][j] = v;
        P[1][i][j] = -v;
      }
    }
    return;
  }
  if (l == 2) {
    const double s3 = 0.5 * SQRT3;
    double q[5][3][3];
    memset(q, 0, sizeof(q));
    q[0][0][1] = q[0][1][0] = s3; /* xy */
    q[1][1][2] = q[1][2][1] = s3; /* yz */
    q[2][0][0] = -0.5;
    q[2][1][1] = -0.5;
    q[2][2][2] = 1.0;             /* z2 */
    q[3][0][2] = q[3][2][0] = s3; /* xz */
    q[4][0][0] = s3;
    q[4][1][1] = -s3; /* x2-y2 */

    double b[5][3], a[5];
    for (int m = 0; m < 5; ++m) {
      for (int i = 0; i < 3; ++i) {
        b[m][i] = q[m][i][0] * n[0] + q[m][i][1] * n[1] + q[m][i][2] * n[2];
      }
      a[m] = n[0] * b[m][0] + n[1] * b[m][1] + n[2] * b[m][2];
    }
    for (int m = 0; m < 5; ++m) {
      for (int mp = 0; mp < 5; ++mp) {
        double dotb =
            b[m][0] * b[mp][0] + b[m][1] * b[mp][1] + b[m][2] * b[mp][2];
        double p0 = 2 * (b[m][k] * a[mp] + b[mp][k] * a[m]);
        dotb = 0;
        for (int i = 0; i < 3; i++)
          dotb += q[m][i][k] * b[mp][i] + q[mp][i][k] * b[m][i];
        double p1 = (2.0 * dotb - 2.0 * p0) / 1.5;
        P[0][m][mp] = p0;
        P[1][m][mp] = p1;
        P[2][m][mp] = -p0 - p1;
      }
    }
  }
}

int many_integrals(G *g, int nr, double **bars, double **cns, double **coefs,
                   double **grads) {
  ShellBar sb[4];
  double sw[4][7][7], dw[4][3][7][7], qw[4][6][7][7];
  int n = g->n, m = g->m, ns = g->s, mm = m * m;
  double Sblk[7][7], Dblk[3][7][7], Qblk[6][7][7];
  for (int h = 0; h < nr; h++) {
    double *bar = bars[h], *grad = grads[h], *D = bar + mm, *Q = D + 3 * mm,
           *H = Q + 6 * mm;
    for (int i = 0; i < m; i++)
      for (int j = 0; j < i; j++) {
        int u = i * m + j, v = j * m + i;
        H[u] = H[v] = .5 * (H[u] + H[v]);
      }
    double *ban = calloc(3 * n, sizeof(double));
    if (!ban)
      return 1;
    for (int i = 0; i < mm; i++)
      for (int k = 0; k < 3; k++)
        ban[3 * g->atom[g->shell[i / m]] + k] -= H[i] * g->D[k * mm + i];
    double *aniso = (double *)calloc((size_t)n * 3, sizeof(double));
    if (!aniso) {
      free(ban);
      return -1;
    }
    for (int A = 0; A < n; ++A) {
      int za = g->z[A];
      for (int B = 0; B < n; ++B) {
        if (A == B)
          continue;
        int zb = g->z[B];
        double vx = g->x[3 * B + 0] - g->x[3 * A + 0];
        double vy = g->x[3 * B + 1] - g->x[3 * A + 1];
        double vz = g->x[3 * B + 2] - g->x[3 * A + 2];
        double r = sqrt(vx * vx + vy * vy + vz * vz);
        if (r <= 1e-15)
          continue;

        double spair =
            0.5 * (elem[za].h0_aniso_scale + elem[zb].h0_aniso_scale);
        double rbar = vd(za, zb) * AATOAU * 0.5 *
                      (elem[za].rvdw_scale + elem[zb].rvdw_scale);
        double arg = -H0_ANISO_EXP * (r - rbar);
        double f = H0_ANISO_EN * spair * 0.5 * (1.0 + erf(arg));

        double *w = ban + 3 * A, df = -H0_ANISO_EXP * H0_ANISO_EN * spair *
                                      exp(-arg * arg) / sqrt(PI) *
                                      (vx * w[0] + vy * w[1] + vz * w[2]) / r;
        for (int k = 0; k < 3; k++) {
          double u = f * w[k] + df * (g->x[3 * B + k] - g->x[3 * A + k]);
          grad[3 * B + k] += u;
          grad[3 * A + k] -= u;
          aniso[3 * A + k] += f * (g->x[3 * B + k] - g->x[3 * A + k]);
        }
      }
    }
    for (int i = 0; i < mm; i++) {
      for (int k = 0; k < 3; k++)
        D[k * mm + i] -= H[i] * aniso[3 * g->atom[g->shell[i / m]] + k];
      double tr = .5 * (Q[i] + Q[2 * mm + i] + Q[5 * mm + i]);
      for (int k = 0; k < 6; k++)
        Q[k * mm + i] =
            1.5 * Q[k * mm + i] - ((k == 0 || k == 2 || k == 5) ? tr : 0);
    }
    free(ban);
    free(aniso);
    for (int t = 0; t < ns; t++) {
      int a = g->atom[t];
      PShell A;
      fill_scf_shell(g, t, &A);
      for (int i = g->ao[t]; i < g->ao[t + 1]; i++)
        cns[h][a] -= H[i * m + i] * SHELL(g, t).kcn;
    }
  }
  for (int t = 0; t < ns; t++) {
    int a = g->atom[t];
    PShell A;
    fill_scf_shell(g, t, &A);
    for (int u = t; u < ns; u++) {
      int b = g->atom[u];
      PShell B;
      fill_scf_shell(g, u, &B);
      for (int h = 0; h < nr; h++) {
        double *bar = bars[h], *D = bar + mm, *Q = D + 3 * mm, *grad = grads[h],
               *bc = coefs[h];
        for (int i = 0; i <= 2 * A.l; i++)
          for (int j = 0; j <= 2 * B.l; j++) {
            int y = (g->ao[t] + i) * m + g->ao[u] + j;
            sw[h][i][j] = bar[y];
            for (int k = 0; k < 3; k++)
              dw[h][k][i][j] = D[k * mm + y];
            for (int k = 0; k < 6; k++)
              qw[h][k][i][j] = Q[k * mm + y];
            if (t != u) {
              int z = (g->ao[u] + j) * m + g->ao[t] + i;
              double delta[3], db[3];
              sw[h][i][j] += bar[z];
              for (int k = 0; k < 3; k++) {
                delta[k] = g->x[3 * b + k] - g->x[3 * a + k];
                dw[h][k][i][j] += D[k * mm + z];
                sw[h][i][j] -= delta[k] * D[k * mm + z];
                db[k] = -g->S[y] * D[k * mm + z];
              }
              for (int k = 0, v = 0; k < 3; k++)
                for (int l = 0; l <= k; l++, v++) {
                  double q = Q[v * mm + z];
                  qw[h][v][i][j] += q;
                  dw[h][l][i][j] -= delta[k] * q;
                  dw[h][k][i][j] -= delta[l] * q;
                  sw[h][i][j] += delta[k] * delta[l] * q;
                  db[k] -= q * g->D[l * mm + z];
                  db[l] -= q * g->D[k * mm + z];
                }
              for (int k = 0; k < 3; k++) {
                grad[3 * b + k] += db[k];
                grad[3 * a + k] -= db[k];
              }
            }
          }

        sb[h] = (ShellBar){sw[h],        dw[h],      qw[h],     grad + 3 * a,
                           grad + 3 * b, bc + 9 * t, bc + 9 * u};
      }
      shell_multi(g->x + 3 * a, g->x + 3 * b, &A, &B, 1, nr, sb);
    }
  }
  /* ---- H0 off-diagonal blocks (A != B), H0 basis + diat scaling ---- */
  for (int t = 0; t < ns; ++t) {
    const Sh *sht = &SHELL(g, t);
    int at = g->atom[t];
    int za = g->z[at];
    int la = sht->l;
    int na = 2 * la + 1;
    int aot = g->ao[t];
    const double *xA = &g->x[3 * at];
    double seA = sht->level - sht->kcn * g->cn[at];
    PShell psA;
    fill_h0_shell(g, t, &psA);

    for (int u = t + 1; u < ns; ++u) {
      const Sh *shu = &SHELL(g, u);
      int au = g->atom[u];
      if (au == at)
        continue;
      int zb = g->z[au];
      int lb = shu->l;
      int nb = 2 * lb + 1;
      int aou = g->ao[u];
      const double *xB = &g->x[3 * au];
      double seB = shu->level - shu->kcn * g->cn[au];
      PShell psB;
      fill_h0_shell(g, u, &psB);

      shell_block(xA, xB, &psA, &psB, 0, Sblk, Dblk, Qblk);

      double rv[3] = {xB[0] - xA[0], xB[1] - xA[1], xB[2] - xA[2]};
      double r = sqrt(rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]);
      double nvec[3];
      if (r > 1e-15) {
        nvec[0] = rv[0] / r;
        nvec[1] = rv[1] / r;
        nvec[2] = rv[2] / r;
      } else {
        nvec[0] = nvec[1] = 0.0;
        nvec[2] = 1.0;
      }

      double kdat[3] = {
          harmonic_pair(elem[za].h0_diat_scale_sig, elem[zb].h0_diat_scale_sig),
          harmonic_pair(elem[za].h0_diat_scale_pi, elem[zb].h0_diat_scale_pi),
          harmonic_pair(elem[za].h0_diat_scale_del,
                        elem[zb].h0_diat_scale_del)};
      double Ss[7][7];
      scale_diatomic_block(la, lb, nvec, kdat, Sblk, Ss);

      double radsum = elem[za].h0_rad + elem[zb].h0_rad;
      double x = (radsum > 0.0) ? r / radsum : 0.0;
      double piA = 1.0 + 2.0 * sht->shpoly2 * x + sht->shpoly4 * r * x;
      double piB = 1.0 + 2.0 * shu->shpoly2 * x + shu->shpoly4 * r * x;
      double fac = 0.5 * (seA + seB) * kshell_pair(la, lb) * piA * piB;

      for (int idx = 0; idx < nr; idx++) {
        double *H = bars[idx] + 10 * mm, *hc = coefs[idx] + 9 * ns,
               *grad = grads[idx], *bcn = cns[idx];
        double W[7][7] = {0}, (*U)[7] = sw[idx], bf = 0, dn[3] = {0};
        for (int i = 0; i < na; i++)
          for (int j = 0; j < nb; j++) {
            W[i][j] = 2 * H[(aot + i) * m + aou + j];
            bf += W[i][j] * Ss[i][j];
            W[i][j] *= fac;
          }
        scale_diatomic_block(la, lb, nvec, kdat, W, U);

        sb[idx] = (ShellBar){
            U,          NULL,      NULL, grad + 3 * at, grad + 3 * au,
            hc + 9 * t, hc + 9 * u};
        if (la <= 2 && lb <= 2) {
          double A[3][7][7], B[3][7][7], dA[3][7][7], dB[3][7][7];
          bond_projectors(la, nvec, A);
          bond_projectors(lb, nvec, B);
          for (int k = 0; k < 3; k++) {
            dproject(la, k, nvec, dA);
            dproject(lb, k, nvec, dB);
            for (int h = 0; h <= la && h <= lb; h++)
              for (int i = 0; i < na; i++)
                for (int j = 0; j < nb; j++)
                  for (int a = 0; a < na; a++)
                    for (int b = 0; b < nb; b++)
                      dn[k] +=
                          kdat[h] * W[i][j] * Sblk[a][b] *
                          (dA[h][i][a] * B[h][b][j] + A[h][i][a] * dB[h][b][j]);
          }
        }
        double v = .5 * bf * kshell_pair(la, lb);
        bcn[at] -= v * piA * piB * sht->kcn;
        bcn[au] -= v * piA * piB * shu->kcn;
        double dr = radsum > 0 ? v * (seA + seB) * 2 *
                                     ((sht->shpoly2 + sht->shpoly4 * r) * piB +
                                      (shu->shpoly2 + shu->shpoly4 * r) * piA) /
                                     radsum
                               : 0;
        for (int k = 0; k < 3; k++)
          dr -= dn[k] * nvec[k] / r;
        for (int k = 0; k < 3; k++) {
          double h = dr * nvec[k] + dn[k] / r;
          grad[3 * au + k] += h;
          grad[3 * at + k] -= h;
        }
      }
      shell_multi(xA, xB, &psA, &psB, 0, nr, sb);
    }
  }
  /* ---- ACP: H += S_pv^T diag(w) S_pv ---- */
  for (int ip = 0; ip < n; ++ip) {
    int zp = g->z[ip];
    const El *ep = &elem[zp];
    const double *xP = &g->x[3 * ip];
    for (int k = 0; k < ep->na; ++k) {
      int lp = ep->al[k];
      double alpha = ep->ae[k];
      double weight = ep->av[k];
      if (weight == 0.0)
        continue;
      if (lp < 0 || lp > 3)
        continue;
      int np = 2 * lp + 1;

      double pcoef = 1.0;
      PShell proj;
      proj.l = lp;
      proj.nprim = 1;
      proj.alpha[0] = alpha;
      proj.coef = &pcoef;

      double *SP = (double *)calloc((size_t)np * (size_t)m, sizeof(double));
      if (!SP)
        return -1;

      for (int t = 0; t < ns; ++t) {
        const Sh *sht = &SHELL(g, t);
        int at = g->atom[t];
        int ls = sht->l;
        int nsph = 2 * ls + 1;
        const double *xS = &g->x[3 * at];
        PShell ps;
        fill_scf_shell(g, t, &ps);

        shell_block(xP, xS, &proj, &ps, 0, Sblk, Dblk, Qblk);
        for (int ma = 0; ma < np; ++ma) {
          size_t row = (size_t)ma * (size_t)m;
          for (int mb = 0; mb < nsph; ++mb)
            SP[row + (size_t)(g->ao[t] + mb)] = Sblk[ma][mb];
        }
      }

      for (int t = 0; t < ns; t++) {
        int a = g->atom[t];
        PShell A;
        fill_scf_shell(g, t, &A);
        double bp[4][9] = {{0}};
        for (int idx = 0; idx < nr; idx++) {
          double *H = bars[idx] + 10 * mm, *grad = grads[idx], *bc = coefs[idx];
          for (int i = 0; i < np; i++)
            for (int j = 0; j <= 2 * A.l; j++) {
              double v = 0;
              for (int h = 0; h < m; h++)
                v += SP[i * m + h] * H[(g->ao[t] + j) * m + h];
              sw[idx][i][j] = 2 * weight * v;
            }

          sb[idx] = (ShellBar){sw[idx],      NULL,    NULL,      grad + 3 * ip,
                               grad + 3 * a, bp[idx], bc + 9 * t};
        }
        shell_multi(xP, g->x + 3 * a, &proj, &A, 0, nr, sb);
      }
      free(SP);
    }
  }
  return 0;
}

int integral_bar(G *g, double *bar, double *bcn, double *bc, double *grad) {
  return many_integrals(g, 1, &bar, &bcn, &bc, &grad);
}
