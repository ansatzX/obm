// SPDX-License-Identifier: LGPL-3.0-or-later
/*
 * Independent pure-C11 g-xTB basis setup.
 *
 * Formula provenance (axtb, LGPL-3.0-or-later):
 *   - ax/eeqbc.rs : EEQ-BC charge model (2.0.1 form, local-charge hardness term absent)
 *   - ax/cn.rs    : g-xTB and q-vSZP basis coordination numbers
 *   - ax/basis.rs : q_eff / SCF- and H0-basis effective charges
 *   - ax/qvszp.rs : contraction, primitive normalization and overlap normalization
 *   - spec.md §§2, 4.1, 4.2; public.c provides the element and global parameters.
 *
 * Conventions used by this file:
 *   - x is in bohr; vd(a,b) from gx.h returns the D3 pair radius in Angstrom.
 *   - The EEQ-BC capacitance uses R^vdW_AB (bohr) =
 *         vd(a,b)[Angstrom] * 0.5 * (s_A + s_B),
 *     which is R^D3(bohr) * (0.5 / aatoau) * (s_A + s_B) with aatoau cancelling.
 */

#include "gx.h"
#include <float.h>



static inline double sqr(double x) { return x * x; }

/* Smoothed square root used by all CN-dependent 2.0.1 terms. */
static inline double fcn(double cn)
{
    return sqrt(cn + 1e-12) - 1e-6;
}

/* Normalized-primitive overlap: (2 sqrt(a b)/(a+b))^(l+3/2). */
static double primitive_overlap(int l, double a, double b)
{
    double base = 2.0 * sqrt(a * b) / (a + b);
    return pow(base, (double)l + 1.5);
}

/*
 * Contract one q-vSZP shell:
 *   alpha_i = sh->exp[i] * expscale
 *   raw_i   = sh->co[i] + sh->env[i] * qeff
 *   c_i     = raw_i / sqrt(sum_ij raw_i raw_j o_ij)
 * The result is written to out[0..8] (zero-padded).
 */
static int contract_shell(const Sh *sh, double expscale, double qeff, double *out)
{
    int ng = sh->ng;
    int l = sh->l;

    for (int i = 0; i < 9; ++i)
        out[i] = 0.0;
    if (ng <= 0)
        return 0;
    if (ng > 9 || l < 0)
        return 1;

    double alpha[9], raw[9], ov[81];
    for (int i = 0; i < ng; ++i) {
        alpha[i] = sh->exp[i] * expscale;
        raw[i] = sh->co[i] + sh->env[i] * qeff;
        if (!(alpha[i] > 0.0) || !isfinite(alpha[i]) || !isfinite(raw[i]))
            return 1;
    }
    for (int i = 0; i < ng; ++i) {
        for (int j = 0; j < ng; ++j) {
            ov[i * 9 + j] = primitive_overlap(l, alpha[i], alpha[j]);
            if (!isfinite(ov[i * 9 + j]))
                return 1;
        }
    }

    double s = 0.0;
    for (int i = 0; i < ng; ++i)
        for (int j = 0; j < ng; ++j)
            s += raw[i] * raw[j] * ov[i * 9 + j];
    if (!(s > 0.0) || !isfinite(s))
        return 1;

    double scale = 1.0 / sqrt(s);
    for (int i = 0; i < ng; ++i) {
        out[i] = raw[i] * scale;
    }
    return 0;
}

/* Dense Gaussian elimination with partial pivoting; b is overwritten by x. */
static int solve_dense(double *A, double *b, int n)
{
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = fabs(A[(size_t)col * (size_t)n + (size_t)col]);
        for (int row = col + 1; row < n; ++row) {
            double v = fabs(A[(size_t)row * (size_t)n + (size_t)col]);
            if (v > best) {
                best = v;
                piv = row;
            }
        }
        if (!(best > 1e-300) || !isfinite(best))
            return 1;
        if (piv != col) {
            for (int k = col; k < n; ++k) {
                double tmp = A[(size_t)col * (size_t)n + (size_t)k];
                A[(size_t)col * (size_t)n + (size_t)k] =
                    A[(size_t)piv * (size_t)n + (size_t)k];
                A[(size_t)piv * (size_t)n + (size_t)k] = tmp;
            }
            double tmp = b[col];
            b[col] = b[piv];
            b[piv] = tmp;
        }
        double diag = A[(size_t)col * (size_t)n + (size_t)col];
        for (int row = col + 1; row < n; ++row) {
            double f = A[(size_t)row * (size_t)n + (size_t)col] / diag;
            if (f == 0.0)
                continue;
            A[(size_t)row * (size_t)n + (size_t)col] = 0.0;
            for (int k = col + 1; k < n; ++k)
                A[(size_t)row * (size_t)n + (size_t)k] -=
                    f * A[(size_t)col * (size_t)n + (size_t)k];
            b[row] -= f * b[col];
        }
    }
    for (int row = n - 1; row >= 0; --row) {
        double sum = b[row];
        for (int k = row + 1; k < n; ++k)
            sum -= A[(size_t)row * (size_t)n + (size_t)k] * b[k];
        double diag = A[(size_t)row * (size_t)n + (size_t)row];
        if (!(fabs(diag) > 1e-300) || !isfinite(diag))
            return 1;
        b[row] = sum / diag;
        if (!isfinite(b[row]))
            return 1;
    }
    return 0;
}

/* Allocate an output buffer only when the caller did not provide one. */
static int ensure_double(double **p, size_t n)
{
    if (n == 0)
        return 0;
    if (*p == NULL) {
        *p = (double *)calloc(n, sizeof(double));
        if (*p == NULL)
            return 1;
    }
    return 0;
}

#include "eeq_vjp.h"
int basis_pair(G *g,double charge,const double*bco,const double*bcn,const double*bq,double*grad)
{
    if (g == NULL || g->n < 0 || g->s < 0)
        return 1;
    int n = g->n;
    int s = g->s;
    if (n == 0)
        return (s == 0) ? 0 : 1;
    if (g->z == NULL || g->x == NULL)
        return 1;
    for (int i = 0; i < n; ++i) {
        int z = g->z[i];
        if (z < 1 || z > 103)
            return 1;
    }

    if ((size_t)n > SIZE_MAX / (size_t)n)
        return 1;
    size_t nn = (size_t)n * (size_t)n;
    if (s > 0 && (size_t)s > SIZE_MAX / 9)
        return 1;

    if (ensure_double(&g->q, (size_t)n) ||
        ensure_double(&g->cn, (size_t)n) ||
        ensure_double(&g->bc, (size_t)n) ||
        ensure_double(&g->co, (size_t)s * 9) ||
        ensure_double(&g->hc, (size_t)s * 9))
        return 1;

    int m = n + 1;
    size_t mm = (size_t)m * (size_t)m;

    double *rmat = NULL, *eeq_cn = NULL, *qloc = NULL;
    double *C = NULL, *x = NULL, *rhs = NULL, *A = NULL;
    double *width = NULL, *hdiag = NULL;
    int fail = 0;

    rmat = (double *)calloc(nn, sizeof(double));
    eeq_cn = (double *)calloc((size_t)n, sizeof(double));
    qloc = (double *)calloc((size_t)n, sizeof(double));
    width = (double *)calloc((size_t)n, sizeof(double));
    hdiag = (double *)calloc((size_t)n, sizeof(double));
    C = (double *)calloc(mm, sizeof(double));
    x = (double *)calloc((size_t)m, sizeof(double));
    rhs = (double *)calloc((size_t)m, sizeof(double));
    A = (double *)calloc(mm, sizeof(double));
    if (!rmat || !eeq_cn || !qloc || !width || !hdiag || !C || !x || !rhs || !A) {
        fail = 1;
        goto cleanup;
    }

    if(!grad)memset(g->cn, 0, (size_t)n * sizeof(double));
    if(!grad)memset(g->bc, 0, (size_t)n * sizeof(double));

    /* Pair distances in bohr. */
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            double r = dist(g->x, i, j);
            rmat[(size_t)i * (size_t)n + (size_t)j] = r;
            rmat[(size_t)j * (size_t)n + (size_t)i] = r;
        }
    }

    /* ---------------- EEQ-BC charges (2.0.1 form) ---------------- */
    for (int i = 0; i < n; ++i)
        qloc[i] = charge / (double)n;

    for (int i = 0; i < n; ++i) {
        int zi = g->z[i];
        for (int j = 0; j < i; ++j) {
            int zj = g->z[j];
            double r = rmat[(size_t)i * (size_t)n + (size_t)j];
            if (r <= CN_CUTOFF) {
                double rc = EEQBC_COV_RADII[zi - 1] + EEQBC_COV_RADII[zj - 1];
                if (rc > 0.0) {
                    double arg = -EEQ_KCN * (r - rc) / pow(rc, EEQ_NORM_EXP);
                    double c = 0.5 * (1.0 + erf(arg));
                    eeq_cn[i] += c;
                    eeq_cn[j] += c;
                    double den = (PAULING_EN[zj - 1] - PAULING_EN[zi - 1]) / EEQ_EN_NORM;
                    qloc[i] += den * c;
                    qloc[j] -= den * c;
                }
            }
        }
    }

    /* Maxwell capacitance matrix C, indices 0..n-1 plus total-charge row n. */
    for (int i = 0; i < n; ++i) {
        int zi = g->z[i];
        for (int j = 0; j < i; ++j) {
            int zj = g->z[j];
            double r = rmat[(size_t)i * (size_t)n + (size_t)j];
            /* vd() returns Angstrom; 0.5*vd*(s_A+s_B) is the 2.0.1 scaled D3 radius in bohr. */
            double rv = 0.5 * vd(zi, zj) *
                        (EEQBC_RVDW_SCALE[zi - 1] + EEQBC_RVDW_SCALE[zj - 1]);
            if (rv <= 0.0) {
                fail = 1;
                goto cleanup;
            }
            double pre = sqrt(EEQBC_CAP[zi - 1] * EEQBC_CAP[zj - 1]);
            double arg = -EEQ_KBC * (r - rv) / rv;
            double cij = pre * 0.5 * (1.0 + erf(arg));
            C[(size_t)i * (size_t)m + (size_t)j] = -cij;
            C[(size_t)j * (size_t)m + (size_t)i] = -cij;
            C[(size_t)i * (size_t)m + (size_t)i] += cij;
            C[(size_t)j * (size_t)m + (size_t)j] += cij;
        }
    }
    C[(size_t)n * (size_t)m + (size_t)n] = 1.0;

    for (int i = 0; i < n; ++i) {
        int zi = g->z[i];
        x[i] = -EEQBC_CHI[zi - 1] +
               EEQBC_KCNCHI[zi - 1] * eeq_cn[i] +
               EEQBC_KQCHI[zi - 1] * qloc[i];
        double avg = EEQBC_AVG_CN[zi - 1];
        if (!(avg > 0.0)) {
            fail = 1;
            goto cleanup;
        }
        width[i] = EEQBC_RAD[zi - 1] *
                   (1.0 - EEQ_KCNRAD * eeq_cn[i] / pow(avg, EEQ_NORM_EXP));
        if (!(width[i] > 0.0) || !isfinite(width[i])) {
            fail = 1;
            goto cleanup;
        }
        hdiag[i] = EEQBC_ETA[zi - 1] + sqrt(2.0 / PI) / width[i];
    }
    x[n] = charge;

    /* rhs = C x */
    for (int i = 0; i < m; ++i) {
        double sum = 0.0;
        for (int k = 0; k < m; ++k)
            sum += C[(size_t)i * (size_t)m + (size_t)k] * x[k];
        rhs[i] = sum;
    }

    /* Bordered symmetric charge equations A (q, lambda) = rhs. */
    for (int i = 0; i < n; ++i) {
        int zi = g->z[i];
        A[(size_t)i * (size_t)m + (size_t)i] =
            hdiag[i] * C[(size_t)i * (size_t)m + (size_t)i] + 1.0;
        for (int j = 0; j < i; ++j) {
            int zj = g->z[j];
            (void)zi;
            (void)zj;
            double r = rmat[(size_t)i * (size_t)n + (size_t)j];
            double wi = width[i], wj = width[j];
            double gam2 = 1.0 / (wi * wi + wj * wj);
            double gij;
            if (r > 0.0)
                gij = erf(sqrt(r * r * gam2)) / r;
            else
                gij = (2.0 / sqrt(PI)) * sqrt(gam2);
            double val = gij * C[(size_t)i * (size_t)m + (size_t)j];
            A[(size_t)i * (size_t)m + (size_t)j] = val;
            A[(size_t)j * (size_t)m + (size_t)i] = val;
        }
        A[(size_t)i * (size_t)m + (size_t)n] = 1.0;
        A[(size_t)n * (size_t)m + (size_t)i] = 1.0;
    }
    A[(size_t)n * (size_t)m + (size_t)n] = 0.0;

    if(grad){fail=charge_pull(g,A,C,x,width,hdiag,bco,bcn,bq,grad);goto cleanup;}
    if (solve_dense(A, rhs, m)) {
        fail = 1;
        goto cleanup;
    }
    for (int i = 0; i < n; ++i) {
        if (!isfinite(rhs[i])) {
            fail = 1;
            goto cleanup;
        }
        g->q[i] = rhs[i];
    }

    /* ---------------- g-xTB CN and q-vSZP basis CN ---------------- */
    for (int i = 0; i < n; ++i) {
        int zi = g->z[i];
        for (int j = 0; j < i; ++j) {
            int zj = g->z[j];
            double r = rmat[(size_t)i * (size_t)n + (size_t)j];
            if (r * r < DBL_EPSILON) /* f64::EPSILON for R^2 < eps */
                continue;
            if (r > CN_CUTOFF)
                continue;

            const double rc_g = elem[zi].cn_rcov + elem[zj].cn_rcov;
            if (rc_g > 0.0) {
                double arg = -GXTB_CN_EXP * (r - rc_g) / rc_g;
                double c = 0.5 * (1.0 + erf(arg));
                g->cn[i] += c;
                g->cn[j] += c;
            }

            const double rc_b = RCOV_BASIS_CN[zi - 1] + RCOV_BASIS_CN[zj - 1];
            if (rc_b > 0.0) {
                double arg = -BASIS_CN_EXP * (r - rc_b) / rc_b;
                double c = 0.5 * (1.0 + erf(arg));
                g->bc[i] += c;
                g->bc[j] += c;
            }
        }
    }

    /* ---------------- q_eff and SCF/H0 contraction coefficients ---------------- */
    for (int t = 0; t < s; ++t) {
        int i = g->atom[t];
        int loc = g->loc[t];
        if (i < 0 || i >= n || loc < 0 || loc >= 4) {
            fail = 1;
            goto cleanup;
        }
        int z = g->z[i];
        if (z < 1 || z > 103) {
            fail = 1;
            goto cleanup;
        }
        const El *el = &elem[z];
        if (loc >= el->ns) {
            fail = 1;
            goto cleanup;
        }
        const Sh *sh = &el->sh[loc];
        double q = g->q[i];
        double bc = g->bc[i];
        double f = fcn(bc);

        /* New-version q_eff; see the provenance note at the top of this file. */
        double q_scf = el->kq * q
                     - el->k1 * q * q
                     + el->k2 * f
                     + el->k3 * q * bc;
        double q_h0  = (el->kq * el->kq_h0_scale) * q
                     - (el->k1 * el->k1_h0_scale) * q * q
                     + (el->k2 * el->k2_h0_scale) * f
                     + (el->k3 * el->k3_h0_scale) * q * bc;

        if (!isfinite(q_scf) || !isfinite(q_h0)) {
            fail = 1;
            goto cleanup;
        }
        if (contract_shell(sh, 1.0, q_scf, &g->co[(size_t)t * 9]) ||
            contract_shell(sh, sh->h0_exp_scale, q_h0, &g->hc[(size_t)t * 9])) {
            fail = 1;
            goto cleanup;
        }
    }

cleanup:
    free(rmat);
    free(eeq_cn);
    free(qloc);
    free(C);
    free(x);
    free(rhs);
    free(A);
    free(width);
    free(hdiag);
    return fail ? 1 : 0;
}
int basis(G*g,double charge){return basis_pair(g,charge,NULL,NULL,NULL,NULL);}
