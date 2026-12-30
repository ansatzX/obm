// SPDX-License-Identifier: LGPL-3.0-or-later
/*
 * Independent C11 implementation of the integral/H0 builder for gx.h.
 *
 * Formula references (read-only):
 *   - axtb / g-xTB sources (LGPL-3.0-or-later): ax/h0.rs, ax/basis.rs, ax/qvszp.rs,
 *     ax/model.rs, ax/cn.rs, ax/params.rs;
 *   - g-xTB 2.0.1 specification: spec.md sections 4.5, 4.5.1 and 4.6;
 *   - parameter globals from axtb g-xTB 2.0.1.
 *
 * AO angular order used here:
 *   s; p = (x, y, z);
 *   d = (xy, yz, z2, xz, x2-y2);
 *   f = real solid harmonics m = -3..3.
 * Real solid harmonics are normalized so that integral over the unit sphere of P^2 dOmega
 * is 4*pi/(2l+1).  g->co / g->hc are coefficients on primitively normalized Gaussians.
 */

#include "gx.h"

/* ------------------------------------------------------------------------- */
/* Global parameters from axtb 2.0.1. */
/* ------------------------------------------------------------------------- */


#define AATOAU 1.8897261246204404
#define SCREEN_CUT 26.907767250513

#define SQRT3  1.7320508075688772935274463415059
#define SQRT6  2.4494897427831780981972840747059
#define SQRT10 3.1622776601683793319988935444327
#define SQRT15 3.8729833462074168851792653997824

typedef struct {
    int l, nprim;
    double alpha[9];
    const double *coef;
} PShell;

typedef struct {
    int ix, iy, iz;
    double c;
} SphTerm;

/* ------------------------------------------------------------------------- */
/* Primitive and angular helpers.                                            */
/* ------------------------------------------------------------------------- */
static double prim_norm(int l, double alpha)
{
    static const double df[4] = {1.0, 1.0, 3.0, 15.0};
    return pow(2.0 * alpha / PI, 0.75) * pow(4.0 * alpha, 0.5 * (double)l)
           / sqrt(df[l]);
}

static int build_cart(int l, int cart[10][3])
{
    int n = 0;
    for (int ix = l; ix >= 0; --ix) {
        for (int iy = l - ix; iy >= 0; --iy) {
            int iz = l - ix - iy;
            cart[n][0] = ix;
            cart[n][1] = iy;
            cart[n][2] = iz;
            ++n;
        }
    }
    return n;
}

static int sph_terms(int l, int m, SphTerm t[4])
{
    for (int i = 0; i < 4; ++i) {
        t[i].ix = t[i].iy = t[i].iz = 0;
        t[i].c = 0.0;
    }
    if (l == 0) {
        if (m != 0) return 0;
        t[0] = (SphTerm){0, 0, 0, 1.0};
        return 1;
    }
    if (l == 1) {
        /* p order: x, y, z */
        if (m == 0) t[0] = (SphTerm){1, 0, 0, 1.0};
        else if (m == 1) t[0] = (SphTerm){0, 1, 0, 1.0};
        else if (m == 2) t[0] = (SphTerm){0, 0, 1, 1.0};
        else return 0;
        return 1;
    }
    if (l == 2) {
        /* d order: xy, yz, z2, xz, x2-y2 */
        const double s3 = 0.5 * SQRT3;
        if (m == 0) {
            t[0] = (SphTerm){1, 1, 0, SQRT3};
            return 1;
        }
        if (m == 1) {
            t[0] = (SphTerm){0, 1, 1, SQRT3};
            return 1;
        }
        if (m == 2) {
            t[0] = (SphTerm){2, 0, 0, -0.5};
            t[1] = (SphTerm){0, 2, 0, -0.5};
            t[2] = (SphTerm){0, 0, 2, 1.0};
            return 3;
        }
        if (m == 3) {
            t[0] = (SphTerm){1, 0, 1, SQRT3};
            return 1;
        }
        if (m == 4) {
            t[0] = (SphTerm){2, 0, 0, s3};
            t[1] = (SphTerm){0, 2, 0, -s3};
            return 2;
        }
        return 0;
    }
    if (l == 3) {
        /* f order: m = -3, -2, -1, 0, +1, +2, +3 */
        const double c10 = 0.25 * SQRT10;
        const double c6  = 0.25 * SQRT6;
        switch (m) {
        case 0: /* m=-3: sqrt(10)/4 * y*(3x^2-y^2) */
            t[0] = (SphTerm){2, 1, 0, 3.0 * c10};
            t[1] = (SphTerm){0, 3, 0, -c10};
            return 2;
        case 1: /* m=-2: sqrt(15)*x*y*z */
            t[0] = (SphTerm){1, 1, 1, SQRT15};
            return 1;
        case 2: /* m=-1: sqrt(6)/4 * y*(5z^2-r^2) */
            t[0] = (SphTerm){2, 1, 0, -c6};
            t[1] = (SphTerm){0, 3, 0, -c6};
            t[2] = (SphTerm){0, 1, 2, 4.0 * c6};
            return 3;
        case 3: /* m=0: z*(5z^2-3r^2)/2 */
            t[0] = (SphTerm){2, 0, 1, -1.5};
            t[1] = (SphTerm){0, 2, 1, -1.5};
            t[2] = (SphTerm){0, 0, 3, 1.0};
            return 3;
        case 4: /* m=+1: sqrt(6)/4 * x*(5z^2-r^2) */
            t[0] = (SphTerm){3, 0, 0, -c6};
            t[1] = (SphTerm){1, 2, 0, -c6};
            t[2] = (SphTerm){1, 0, 2, 4.0 * c6};
            return 3;
        case 5: /* m=+2: sqrt(15)/2 * z*(x^2-y^2) */
            t[0] = (SphTerm){2, 0, 1, 0.5 * SQRT15};
            t[1] = (SphTerm){0, 2, 1, -0.5 * SQRT15};
            return 2;
        case 6: /* m=+3: sqrt(10)/4 * x*(x^2-3y^2) */
            t[0] = (SphTerm){3, 0, 0, c10};
            t[1] = (SphTerm){1, 2, 0, -3.0 * c10};
            return 2;
        default:
            return 0;
        }
    }
    return 0;
}

static int cart_index(const int cart[10][3], int ncart, int ix, int iy, int iz)
{
    for (int i = 0; i < ncart; ++i) {
        if (cart[i][0] == ix && cart[i][1] == iy && cart[i][2] == iz)
            return i;
    }
    return -1;
}

static void build_sph_matrix(int l, const int cart[10][3], int ncart,
                             double C[7][10])
{
    int ns = 2 * l + 1;
    for (int m = 0; m < 7; ++m)
        for (int c = 0; c < 10; ++c)
            C[m][c] = 0.0;
    for (int m = 0; m < ns; ++m) {
        SphTerm terms[4];
        int nt = sph_terms(l, m, terms);
        for (int k = 0; k < nt; ++k) {
            int idx = cart_index(cart, ncart, terms[k].ix, terms[k].iy, terms[k].iz);
            if (idx >= 0) C[m][idx] += terms[k].c;
        }
    }
}

static void transform_block(const double src[10][10], double dst[7][7],
                            int na, int nb,
                            const double CA[7][10], const double CB[7][10],
                            int nca, int ncb)
{
    double tmp[7][10];
    for (int ma = 0; ma < na; ++ma) {
        for (int cb = 0; cb < ncb; ++cb) {
            double s = 0.0;
            for (int ca = 0; ca < nca; ++ca)
                s += CA[ma][ca] * src[ca][cb];
            tmp[ma][cb] = s;
        }
    }
    for (int ma = 0; ma < na; ++ma) {
        for (int mb = 0; mb < nb; ++mb) {
            double s = 0.0;
            for (int cb = 0; cb < ncb; ++cb)
                s += tmp[ma][cb] * CB[mb][cb];
            dst[ma][mb] = s;
        }
    }
}

/*
 * Contracted block of two shells.  mode=0 computes overlap only; mode=1 computes
 * overlap, dipole and raw quadrupole moments relative to center A (the row center).
 */
static void shell_block(const double A[3], const double B[3],
                        const PShell *sa, const PShell *sb, int mode,
                        double Sblk[7][7], double Dblk[3][7][7],
                        double Qblk[6][7][7])
{
    for (int i = 0; i < 7; ++i) {
        for (int j = 0; j < 7; ++j) {
            Sblk[i][j] = 0.0;
            if (mode) {
                for (int x = 0; x < 3; ++x) Dblk[x][i][j] = 0.0;
                for (int q = 0; q < 6; ++q) Qblk[q][i][j] = 0.0;
            }
        }
    }

    int la = sa->l, lb = sb->l;
    if (la < 0 || la > 3 || lb < 0 || lb > 3) return;

    int cartA[10][3], cartB[10][3];
    int nca = build_cart(la, cartA);
    int ncb = build_cart(lb, cartB);
    double CA[7][10], CB[7][10];
    build_sph_matrix(la, cartA, nca, CA);
    build_sph_matrix(lb, cartB, ncb, CB);

    double TS[10][10];
    double TD[3][10][10];
    double TQ[6][10][10];
    memset(TS, 0, sizeof(TS));
    if (mode) {
        memset(TD, 0, sizeof(TD));
        memset(TQ, 0, sizeof(TQ));
    }

    double dx = B[0] - A[0];
    double dy = B[1] - A[1];
    double dz = B[2] - A[2];
    double R2 = dx * dx + dy * dy + dz * dz;

    double normB[9];
    for(int j=0;j<sb->nprim;j++)normB[j]=sb->coef[j]*prim_norm(lb,sb->alpha[j]);
    for (int ip = 0; ip < sa->nprim; ++ip) {
        double alpha = sa->alpha[ip];
        double ca = sa->coef[ip]*prim_norm(la, alpha);
        if (alpha <= 0.0 || ca == 0.0) continue;
        for (int jp = 0; jp < sb->nprim; ++jp) {
            double beta = sb->alpha[jp];
            double cb = normB[jp];
            if (beta <= 0.0 || cb == 0.0) continue;

            double p = alpha + beta;
            if (alpha * beta * R2 / p > SCREEN_CUT) continue;

            double invp = 1.0 / p;
            double mu = alpha * beta * invp;
            double pref = exp(-mu * R2);
            double cpref = pref * ca * cb;

            double Pc[3];
            Pc[0] = (alpha * A[0] + beta * B[0]) * invp;
            Pc[1] = (alpha * A[1] + beta * B[1]) * invp;
            Pc[2] = (alpha * A[2] + beta * B[2]) * invp;

            double dA[3], dB[3];
            for (int d = 0; d < 3; ++d) {
                dA[d] = Pc[d] - A[d];
                dB[d] = Pc[d] - B[d];
            }

            /* M[d][i][j][n]: integral of (u+dA)^i (u+dB)^j (u+dA)^n exp(-p u^2). */
            double M[3][4][4][3];
            double u=0.5*invp,base=sqrt(PI*invp);
            for(int dim=0;dim<3;dim++){
                double t[6][4],a=dA[dim],b=dB[dim];
                t[0][0]=base;
                int hi=la+(mode?2:0);
                for(int i=1;i<=hi;i++)t[i][0]=a*t[i-1][0]+(i>1?(i-1)*u*t[i-2][0]:0);
                for(int j=1;j<=lb;j++)for(int i=0;i<=hi;i++)
                    t[i][j]=b*t[i][j-1]+(i?i*u*t[i-1][j-1]:0)+(j>1?(j-1)*u*t[i][j-2]:0);
                for(int i=0;i<=la;i++)for(int j=0;j<=lb;j++){
                    M[dim][i][j][0]=t[i][j];
                    if(mode){M[dim][i][j][1]=t[i+1][j];M[dim][i][j][2]=t[i+2][j];}
                }
            }
            for (int ia = 0; ia < nca; ++ia) {
                int ax = cartA[ia][0], ay = cartA[ia][1], az = cartA[ia][2];
                for (int ib = 0; ib < ncb; ++ib) {
                    int bx = cartB[ib][0], by = cartB[ib][1], bz = cartB[ib][2];
                    double x0 = M[0][ax][bx][0];
                    double y0 = M[1][ay][by][0];
                    double z0 = M[2][az][bz][0];
                    double w = cpref;
                    TS[ia][ib] += w * x0 * y0 * z0;
                    if (mode) {
                        double x1 = M[0][ax][bx][1], x2 = M[0][ax][bx][2];
                        double y1 = M[1][ay][by][1], y2 = M[1][ay][by][2];
                        double z1 = M[2][az][bz][1], z2 = M[2][az][bz][2];
                        TD[0][ia][ib] += w * x1 * y0 * z0;
                        TD[1][ia][ib] += w * x0 * y1 * z0;
                        TD[2][ia][ib] += w * x0 * y0 * z1;
                        TQ[0][ia][ib] += w * x2 * y0 * z0; /* xx */
                        TQ[1][ia][ib] += w * x1 * y1 * z0; /* xy */
                        TQ[2][ia][ib] += w * x0 * y2 * z0; /* yy */
                        TQ[3][ia][ib] += w * x1 * y0 * z1; /* xz */
                        TQ[4][ia][ib] += w * x0 * y1 * z1; /* yz */
                        TQ[5][ia][ib] += w * x0 * y0 * z2; /* zz */
                    }
                }
            }
        }
    }

    int na = 2 * la + 1, nb = 2 * lb + 1;
    transform_block(TS, Sblk, na, nb, CA, CB, nca, ncb);
    if (mode) {
        for (int x = 0; x < 3; ++x)
            transform_block(TD[x], Dblk[x], na, nb, CA, CB, nca, ncb);
        for (int q = 0; q < 6; ++q)
            transform_block(TQ[q], Qblk[q], na, nb, CA, CB, nca, ncb);
    }
}

/* ------------------------------------------------------------------------- */
/* H0 diatomic-frame projector scaling (sigma, pi, delta).                   */
/* ------------------------------------------------------------------------- */
static void bond_projectors(int l, const double n[3], double P[3][7][7])
{
    memset(P, 0, sizeof(double) * 3 * 7 * 7);
    if (l == 0) {
        P[0][0][0] = 1.0;
        return;
    }
    if (l == 1) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                double v = n[i] * n[j];
                P[0][i][j] = v;
                P[1][i][j] = (i == j ? 1.0 : 0.0) - v;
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
        q[4][1][1] = -s3;             /* x2-y2 */

        double b[5][3], a[5];
        for (int m = 0; m < 5; ++m) {
            for (int i = 0; i < 3; ++i) {
                b[m][i] = q[m][i][0] * n[0] + q[m][i][1] * n[1]
                          + q[m][i][2] * n[2];
            }
            a[m] = n[0] * b[m][0] + n[1] * b[m][1] + n[2] * b[m][2];
        }
        for (int m = 0; m < 5; ++m) {
            for (int mp = 0; mp < 5; ++mp) {
                double dotb = b[m][0] * b[mp][0] + b[m][1] * b[mp][1]
                              + b[m][2] * b[mp][2];
                double p0 = a[m] * a[mp];
                double p1 = (2.0 * dotb - 2.0 * p0) / 1.5;
                P[0][m][mp] = p0;
                P[1][m][mp] = p1;
                P[2][m][mp] = (m == mp ? 1.0 : 0.0) - p0 - p1;
            }
        }
    }
}

static void scale_diatomic_block(int la, int lb, const double n[3],
                                 const double k[3], const double S[7][7],
                                 double out[7][7])
{
    int na = 2 * la + 1, nb = 2 * lb + 1;
    memset(out, 0, sizeof(double) * 7 * 7);
    if (la > 2 || lb > 2) {
        for (int i = 0; i < na; ++i)
            for (int j = 0; j < nb; ++j)
                out[i][j] = S[i][j];
        return;
    }

    double PA[3][7][7], PB[3][7][7];
    bond_projectors(la, n, PA);
    bond_projectors(lb, n, PB);

    int mmax = (la < lb ? la : lb);
    for (int mu = 0; mu <= mmax; ++mu) {
        double tmp[7][7];
        for (int i = 0; i < na; ++i) {
            for (int j = 0; j < nb; ++j) {
                double sum = 0.0;
                for (int a = 0; a < na; ++a)
                    sum += PA[mu][i][a] * S[a][j];
                tmp[i][j] = sum;
            }
        }
        for (int i = 0; i < na; ++i) {
            for (int j = 0; j < nb; ++j) {
                double sum = 0.0;
                for (int b = 0; b < nb; ++b)
                    sum += tmp[i][b] * PB[mu][b][j];
                out[i][j] += k[mu] * sum;
            }
        }
    }
}

static double harmonic_pair(double a, double b)
{
    if (a == 0.0 || b == 0.0) return 0.0;
    return 2.0 / (1.0 / a + 1.0 / b);
}

static double kshell_pair(int la, int lb)
{
    const double kd[4] = {H0_KSS, H0_KPP, H0_KDD, H0_KFF};
    if (la < 0 || la > 3 || lb < 0 || lb > 3) return 0.0;
    if (la == lb) return kd[la];
    if ((la == 2 && lb == 3) || (la == 3 && lb == 2)) return H0_KDF;
    return 0.5 * (kd[la] + kd[lb]);
}

/* ------------------------------------------------------------------------- */
/* Shell builders.                                                           */
/* ------------------------------------------------------------------------- */
static void fill_scf_shell(const G *g, int t, PShell *ps)
{
    const Sh *sh = &SHELL(g, t);
    ps->l = sh->l;
    ps->nprim = sh->ng;
    for (int k = 0; k < sh->ng; ++k) ps->alpha[k] = sh->exp[k];
    ps->coef = &g->co[(size_t)t * 9];
}

static void fill_h0_shell(const G *g, int t, PShell *ps)
{
    const Sh *sh = &SHELL(g, t);
    ps->l = sh->l;
    ps->nprim = sh->ng;
    for (int k = 0; k < sh->ng; ++k)
        ps->alpha[k] = sh->exp[k] * sh->h0_exp_scale;
    ps->coef = &g->hc[(size_t)t * 9];
}

/* ------------------------------------------------------------------------- */
/* Main integral builder.                                                    */
/* ------------------------------------------------------------------------- */
int integrals(G *g)
{
    const int n = g->n;
    const int m = g->m;
    const int ns = g->s;
    const size_t mm = (size_t)m * (size_t)m;

    memset(g->S, 0, mm * sizeof(double));
    memset(g->D, 0, 3 * mm * sizeof(double));
    memset(g->Q, 0, 6 * mm * sizeof(double));
    memset(g->H, 0, mm * sizeof(double));

    double Sblk[7][7], Dblk[3][7][7], Qblk[6][7][7];

    /* ---- SCF basis S, D and raw quadrupole Q (row-center moments) ---- */
    for (int t = 0; t < ns; ++t) {
        const Sh *sht = &SHELL(g, t);
        int at = g->atom[t];
        int la = sht->l;
        int na = 2 * la + 1;
        int aot = g->ao[t];
        const double *xA = &g->x[3 * at];
        PShell psA;
        fill_scf_shell(g, t, &psA);

        for (int u = t; u < ns; ++u) {
            const Sh *shu = &SHELL(g, u);
            int au = g->atom[u];
            int lb = shu->l;
            int nb = 2 * lb + 1;
            int aou = g->ao[u];
            const double *xB = &g->x[3 * au];
            PShell psB;
            fill_scf_shell(g, u, &psB);

            shell_block(xA, xB, &psA, &psB, 1, Sblk, Dblk, Qblk);

            if (t == u) {
                for (int i = 0; i < na; ++i) {
                    size_t ri = (size_t)(aot + i) * (size_t)m;
                    for (int j = 0; j < nb; ++j) {
                        size_t ij = ri + (size_t)(aou + j);
                        g->S[ij] = Sblk[i][j];
                        for (int x = 0; x < 3; ++x)
                            g->D[(size_t)x * mm + ij] = Dblk[x][i][j];
                        for (int q = 0; q < 6; ++q)
                            g->Q[(size_t)q * mm + ij] = Qblk[q][i][j];
                    }
                }
            } else {
                double dlt[3] = {
                    g->x[3 * au + 0] - g->x[3 * at + 0],
                    g->x[3 * au + 1] - g->x[3 * at + 1],
                    g->x[3 * au + 2] - g->x[3 * at + 2]
                };
                for (int i = 0; i < na; ++i) {
                    size_t rowA = (size_t)(aot + i) * (size_t)m;
                    for (int j = 0; j < nb; ++j) {
                        size_t colB = (size_t)(aou + j);
                        size_t ij = rowA + colB;
                        size_t ji = (size_t)(aou + j) * (size_t)m
                                    + (size_t)(aot + i);
                        double sv = Sblk[i][j];
                        g->S[ij] = sv;
                        g->S[ji] = sv;

                        double dval[3];
                        for (int x = 0; x < 3; ++x) {
                            dval[x] = Dblk[x][i][j];
                            g->D[(size_t)x * mm + ij] = dval[x];
                            g->D[(size_t)x * mm + ji] = dval[x] - dlt[x] * sv;
                        }
                        for (int q = 0; q < 6; ++q) {
                            double qval = Qblk[q][i][j];
                            g->Q[(size_t)q * mm + ij] = qval;
                        }
                        /* raw second moments about row center B */
                        g->Q[0 * mm + ji] = Qblk[0][i][j]
                            - 2.0 * dlt[0] * dval[0]
                            + dlt[0] * dlt[0] * sv;
                        g->Q[1 * mm + ji] = Qblk[1][i][j]
                            - dlt[0] * dval[1] - dlt[1] * dval[0]
                            + dlt[0] * dlt[1] * sv;
                        g->Q[2 * mm + ji] = Qblk[2][i][j]
                            - 2.0 * dlt[1] * dval[1]
                            + dlt[1] * dlt[1] * sv;
                        g->Q[3 * mm + ji] = Qblk[3][i][j]
                            - dlt[0] * dval[2] - dlt[2] * dval[0]
                            + dlt[0] * dlt[2] * sv;
                        g->Q[4 * mm + ji] = Qblk[4][i][j]
                            - dlt[1] * dval[2] - dlt[2] * dval[1]
                            + dlt[1] * dlt[2] * sv;
                        g->Q[5 * mm + ji] = Qblk[5][i][j]
                            - 2.0 * dlt[2] * dval[2]
                            + dlt[2] * dlt[2] * sv;
                    }
                }
            }
        }
    }

    /* Symmetrize overlap (the program averages the two ordered evaluations). */
    for (int i = 0; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            size_t ij = (size_t)i * (size_t)m + (size_t)j;
            size_t ji = (size_t)j * (size_t)m + (size_t)i;
            double avg = 0.5 * (g->S[ij] + g->S[ji]);
            g->S[ij] = g->S[ji] = avg;
        }
    }

    /* ---- H0 diagonal self energies ---- */
    for (int t = 0; t < ns; ++t) {
        const Sh *sh = &SHELL(g, t);
        int at = g->atom[t];
        double se = sh->level - sh->kcn * g->cn[at];
        int la = sh->l;
        int na = 2 * la + 1;
        int aot = g->ao[t];
        for (int i = 0; i < na; ++i) {
            size_t idx = (size_t)(aot + i) * (size_t)m + (size_t)(aot + i);
            g->H[idx] += se;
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
            if (au == at) continue;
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
                harmonic_pair(elem[za].h0_diat_scale_sig,
                              elem[zb].h0_diat_scale_sig),
                harmonic_pair(elem[za].h0_diat_scale_pi,
                              elem[zb].h0_diat_scale_pi),
                harmonic_pair(elem[za].h0_diat_scale_del,
                              elem[zb].h0_diat_scale_del)
            };
            double Ss[7][7];
            scale_diatomic_block(la, lb, nvec, kdat, Sblk, Ss);

            double radsum = elem[za].h0_rad + elem[zb].h0_rad;
            double x = (radsum > 0.0) ? r / radsum : 0.0;
            double piA = 1.0 + 2.0 * sht->shpoly2 * x
                         + sht->shpoly4 * r * x;
            double piB = 1.0 + 2.0 * shu->shpoly2 * x
                         + shu->shpoly4 * r * x;
            double fac = 0.5 * (seA + seB) * kshell_pair(la, lb) * piA * piB;

            for (int i = 0; i < na; ++i) {
                for (int j = 0; j < nb; ++j) {
                    double val = fac * Ss[i][j];
                    g->H[(size_t)(aot + i) * (size_t)m + (size_t)(aou + j)] += val;
                    g->H[(size_t)(aou + j) * (size_t)m + (size_t)(aot + i)] += val;
                }
            }
        }
    }

    /* ---- H0 anisotropy (atomic dipole shift) ---- */
    double *aniso = (double *)calloc((size_t)n * 3, sizeof(double));
    if (!aniso) return -1;
    for (int A = 0; A < n; ++A) {
        int za = g->z[A];
        for (int B = 0; B < n; ++B) {
            if (A == B) continue;
            int zb = g->z[B];
            double vx = g->x[3 * B + 0] - g->x[3 * A + 0];
            double vy = g->x[3 * B + 1] - g->x[3 * A + 1];
            double vz = g->x[3 * B + 2] - g->x[3 * A + 2];
            double r = sqrt(vx * vx + vy * vy + vz * vz);
            if (r <= 1e-15) continue;

            double spair = 0.5 * (elem[za].h0_aniso_scale
                                  + elem[zb].h0_aniso_scale);
            double rbar = vd(za, zb) * AATOAU
                          * 0.5 * (elem[za].rvdw_scale
                                   + elem[zb].rvdw_scale);
            double arg = -H0_ANISO_EXP * (r - rbar);
            double f = H0_ANISO_EN * spair * 0.5 * (1.0 + erf(arg));
            aniso[3 * A + 0] += f * vx;
            aniso[3 * A + 1] += f * vy;
            aniso[3 * A + 2] += f * vz;
        }
    }
    for (int i = 0; i < m; ++i) {
        int ai = g->atom[g->shell[i]];
        for (int j = 0; j < m; ++j) {
            int aj = g->atom[g->shell[j]];
            size_t ij = (size_t)i * (size_t)m + (size_t)j;
            size_t ji = (size_t)j * (size_t)m + (size_t)i;
            double tsum = 0.0;
            for (int x = 0; x < 3; ++x) {
                tsum += aniso[3 * ai + x] * g->D[(size_t)x * mm + ij]
                        + aniso[3 * aj + x] * g->D[(size_t)x * mm + ji];
            }
            g->H[ij] += -0.5 * tsum;
        }
    }
    free(aniso);

    /* ---- ACP: H += S_pv^T diag(w) S_pv ---- */
    for (int ip = 0; ip < n; ++ip) {
        int zp = g->z[ip];
        const El *ep = &elem[zp];
        const double *xP = &g->x[3 * ip];
        for (int k = 0; k < ep->na; ++k) {
            int lp = ep->al[k];
            double alpha = ep->ae[k];
            double weight = ep->av[k];
            if (weight == 0.0) continue;
            if (lp < 0 || lp > 3) continue;
            int np = 2 * lp + 1;

            double pcoef = 1.0;
            PShell proj;
            proj.l = lp;
            proj.nprim = 1;
            proj.alpha[0] = alpha;
            proj.coef = &pcoef;

            double *SP = (double *)calloc((size_t)np * (size_t)m, sizeof(double));
            if (!SP) return -1;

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

            for (int ma = 0; ma < np; ++ma) {
                const double *v = &SP[(size_t)ma * (size_t)m];
                for (int mu = 0; mu < m; ++mu) {
                    if (v[mu] == 0.0) continue;
                    double wv = weight * v[mu];
                    size_t row = (size_t)mu * (size_t)m;
                    for (int nu = 0; nu < m; ++nu) {
                        if (v[nu] == 0.0) continue;
                        g->H[row + (size_t)nu] += wv * v[nu];
                    }
                }
            }
            free(SP);
        }
    }

    for(size_t i=0;i<mm;i++){
        double t=(g->Q[i]+g->Q[2*mm+i]+g->Q[5*mm+i])*0.5;
        for(int k=0;k<6;k++)g->Q[k*mm+i]=1.5*g->Q[k*mm+i]-((k==0||k==2||k==5)?t:0.);
    }
    return 0;
}
