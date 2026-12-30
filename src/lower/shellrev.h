// SPDX-License-Identifier: LGPL-3.0-or-later
/*
 * Manual reverse-mode derivative (VJP) of shell_block() in int2.c.
 * Include after "int2.c" in the same translation unit.
 */
#ifndef GX_SHELLREV_H
#define GX_SHELLREV_H

typedef struct {
  const double (*S)[7], (*D)[7][7], (*Q)[7][7];
  double *a, *b, *ca, *cb;
} ShellBar;
static void shell_multi(const double A[3], const double B[3], const PShell *sa,
                        const PShell *sb, int mode, int nr, ShellBar *bars) {
  if (!sa || !sb)
    return;
  int la = sa->l, lb = sb->l;
  if (la < 0 || la > 3 || lb < 0 || lb > 3)
    return;

  double dx = B[0] - A[0];
  double dy = B[1] - A[1];
  double dz = B[2] - A[2];
  double R2 = dx * dx + dy * dy + dz * dz;

  /* Only skip a shell if every primitive fails the same forward screen.
     A zero overlap due to angular symmetry is not a derivative screen. */
  int live = 0;
  for (int i = 0; i < sa->nprim && !live; i++)
    for (int j = 0; j < sb->nprim; j++) {
      double u = sa->alpha[i], v = sb->alpha[j];
      if (u * v * R2 / (u + v) <= SCREEN_CUT) {
        live = 1;
        break;
      }
    }
  if (!live)
    return;
  int cartA[10][3], cartB[10][3];
  int nca = build_cart(la, cartA);
  int ncb = build_cart(lb, cartB);
  double CA[7][10], CB[7][10];
  build_sph_matrix(la, cartA, nca, CA);
  build_sph_matrix(lb, cartB, ncb, CB);

  int na = 2 * la + 1, nb = 2 * lb + 1;
  int nch = mode ? 10 : 1;

  /*
   * Pull the spherical AO gradients back to Cartesian primitive gradients.
   * Channel order:
   *   0:S, 1..3:D(x,y,z), 4..9:Q(xx,xy,yy,xz,yz,zz).
   */
  double gch[10][10][10][4];
  memset(gch, 0, sizeof(gch));
  for (int h = 0; h < nr; h++)
    for (int ma = 0; ma < na; ++ma) {
      for (int mb = 0; mb < nb; ++mb) {
        double gs = bars[h].S[ma][mb];
        for (int ca = 0; ca < nca; ++ca) {
          double ca_val = CA[ma][ca];
          if (ca_val == 0.0)
            continue;
          for (int cb = 0; cb < ncb; ++cb) {
            double fac = ca_val * CB[mb][cb];
            if (fac == 0.0)
              continue;
            gch[0][ca][cb][h] += fac * gs;
            if (mode) {
              for (int x = 0; x < 3; ++x)
                gch[1 + x][ca][cb][h] += fac * bars[h].D[x][ma][mb];
              for (int q = 0; q < 6; ++q)
                gch[4 + q][ca][cb][h] += fac * bars[h].Q[q][ma][mb];
            }
          }
        }
      }
    }

  static const int ch_n[10][3] = {
      {0, 0, 0}, /* S   */
      {1, 0, 0}, /* Dx  */
      {0, 1, 0}, /* Dy  */
      {0, 0, 1}, /* Dz  */
      {2, 0, 0}, /* Qxx */
      {1, 1, 0}, /* Qxy */
      {0, 2, 0}, /* Qyy */
      {1, 0, 1}, /* Qxz */
      {0, 1, 1}, /* Qyz */
      {0, 0, 2}  /* Qzz */
  };

  double nbval[9];
  for (int j = 0; j < sb->nprim; j++)
    nbval[j] = prim_norm(lb, sb->alpha[j]);
  for (int ip = 0; ip < sa->nprim; ++ip) {
    double alpha = sa->alpha[ip];
    if (alpha <= 0.0)
      continue;
    double norm_a = prim_norm(la, alpha);
    double ca = sa->coef[ip] * norm_a;

    for (int jp = 0; jp < sb->nprim; ++jp) {
      double beta = sb->alpha[jp];
      if (beta <= 0.0)
        continue;
      double norm_b = nbval[jp];
      double cb = sb->coef[jp] * norm_b;

      double p = alpha + beta;
      if (alpha * beta * R2 / p > SCREEN_CUT)
        continue;

      double invp = 1.0 / p;
      double mu = alpha * beta * invp;
      double pref = exp(-mu * R2);
      double cpref = pref * ca * cb;

      double Pc[3], dA[3], dB[3];
      for (int d = 0; d < 3; ++d) {
        Pc[d] = (alpha * A[d] + beta * B[d]) * invp;
        dA[d] = Pc[d] - A[d];
        dB[d] = Pc[d] - B[d];
      }

      /* M[dim][i][j][n] and its derivative with respect to B[dim]. */
      double M[3][4][4][3];
      double DB[3][4][4][3];
      int hi = la + (mode ? 2 : 0);
      double u = .5 * invp, base = sqrt(PI * invp);
      for (int d = 0; d < 3; d++) {
        double t[6][4], a = dA[d], b = dB[d];
        t[0][0] = base;
        for (int i = 1; i <= hi; i++)
          t[i][0] = a * t[i - 1][0] + (i > 1 ? (i - 1) * u * t[i - 2][0] : 0);
        for (int j = 1; j <= lb; j++)
          for (int i = 0; i <= hi; i++)
            t[i][j] = b * t[i][j - 1] + (i ? i * u * t[i - 1][j - 1] : 0) +
                      (j > 1 ? (j - 1) * u * t[i][j - 2] : 0);
        for (int i = 0; i <= la; i++)
          for (int j = 0; j <= lb; j++)
            for (int n = 0; n <= (mode ? 2 : 0); n++) {
              int h = i + n;
              M[d][i][j][n] = t[h][j];
              DB[d][i][j][n] = invp * ((h ? beta * h * t[h - 1][j] : 0) -
                                       (j ? alpha * j * t[h][j - 1] : 0));
            }
      }
      double gw[4] = {0};
      double gbvec[4][3] = {{0}};
      for (int ia = 0; ia < nca; ++ia) {
        int ax = cartA[ia][0], ay = cartA[ia][1], az = cartA[ia][2];
        for (int ib = 0; ib < ncb; ++ib) {
          int bx = cartB[ib][0], by = cartB[ib][1], bz = cartB[ib][2];
          for (int c = 0; c < nch; ++c) {
            int nx = ch_n[c][0];
            int ny = ch_n[c][1];
            int nz = ch_n[c][2];
            double mx = M[0][ax][bx][nx];
            double my = M[1][ay][by][ny];
            double mz = M[2][az][bz][nz];
            double dmx = DB[0][ax][bx][nx];
            double dmy = DB[1][ay][by][ny];
            double dmz = DB[2][az][bz][nz];

            double fac = mx * my * mz, fx = cpref * dmx * my * mz,
                   fy = cpref * mx * dmy * mz, fz = cpref * mx * my * dmz;
            for (int h = 0; h < nr; h++) {
              double gb = gch[c][ia][ib][h];
              gw[h] += gb * fac;
              gbvec[h][0] += gb * fx;
              gbvec[h][1] += gb * fy;
              gbvec[h][2] += gb * fz;
            }
          }
        }
      }

      /* Derivative of exp(-mu R^2) with respect to B; A gets -B. */
      for (int h = 0; h < nr; h++) {
        double gW = gw[h], *gB = gbvec[h];
        double pref_g = cpref * gW;
        for (int d = 0; d < 3; ++d)
          gB[d] += pref_g * (-2.0 * mu * (B[d] - A[d]));

        /* Primitive-normalized contraction coefficient derivatives. */
        bars[h].ca[ip] += gW * pref * cb * norm_a;
        bars[h].cb[jp] += gW * pref * ca * norm_b;

        for (int d = 0; d < 3; ++d) {
          bars[h].b[d] += gB[d];
          bars[h].a[d] -= gB[d];
        }
      }
    }
  }
}
static void shell_vjp(const double A[3], const double B[3], const PShell *sa,
                      const PShell *sb, int mode, const double Sbar[7][7],
                      const double Dbar[3][7][7], const double Qbar[6][7][7],
                      double bA[3], double bB[3], double bca[9],
                      double bcb[9]) {

  ShellBar one = {Sbar, Dbar, Qbar, bA, bB, bca, bcb};
  shell_multi(A, B, sa, sb, mode, 1, &one);
}

#endif /* GX_SHELLREV_H */
