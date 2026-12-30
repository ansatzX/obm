/* SPDX-License-Identifier: LGPL-3.0-or-later
 *
 * Independent pure-C11 closed-shell g-xTB SCF driver.
 *
 * Provenance / formula reference:
 *   - Public axtb Rust sources under ax/ (LGPL-3.0-or-later), in particular
 *     ax/scf.rs, ax/coulomb.rs, ax/exchange.rs, ax/repulsion.rs,
 *     ax/mulliken.rs, ax/fock.rs, ax/fermi.rs, ax/occupations.rs;
 *   - spec.md sections 4.16-4.17 (exact Fock derivative and closed-shell SCF);
 *   - parameter source axtb 2.0.1, element/shell
 *     parameters are those already loaded into elem[]/G by basis()/integrals().
 * No axtb code was copied; this is an independent C implementation.
 *
 * Interfaces used from gx.h:
 *   basis(), integrals(), disp(), electro(), aes(), exchange() are external.
 *   Their potential/Fock outputs are accumulative; every call below starts from
 *   zeroed buffers.  qs[s] is the positive shell charge n0_s - Mulliken population,
 *   qa[A] is the positive atomic charge sum_{s in A} qs[s], and d/quad handed to
 *   aes() are the atomic negative-electron dipoles and traceless quadrupoles
 *   d[A*3+x] = -sum_{mu in A} (P D_x)_{mu mu},
 *   quad[A*6+c] = -sum_{mu in A} (P Q_c)_{mu mu}.
 *
 * terms[16] layout (Eh; gx_fixed has no entropy and no SCF diagnostics):
 *   [0]  E_inc   sum_A elem[z_A].increment
 *   [1]  E_H     Tr(G->H P), one-electron H0 + anisotropy + ACP
 *   [2]  E_iso   return value of electro() (isotropic charge terms and any
 *                charge-coupled repulsion bundled by electro())
 *   [3]  E_aes   return value of aes()
 *   [4]  E_x     return value of exchange()
 *   [5]  E_spin  spin-polarization energy (0 for closed shell)
 *   [6]  E_disp  return value of disp() (dispersion and any classical bundle
 *                returned by disp())
 *   [7]  E_ts    electronic entropy term -TS (<= 0; 0 in gx_fixed / at 0 K)
 *   [8]  E_el0   E_H + E_iso + E_aes + E_x + E_spin + E_disp (no entropy)
 *   [9]  E_el    E_el0 + E_ts
 *   [10] E_tot   E_inc + E_el (equals the returned total energy / *energy)
 *   [11] dE      final |E_k - E_{k-1}| (0 in gx_fixed)
 *   [12] rmsF    final RMS of F_k - Ftilde_{k-1} over the full m*m Fock vector
 *   [13] iter    SCF iterations performed (0 in gx_fixed)
 *   [14] conv    1 if converged, 0 otherwise (1 in gx_fixed)
 *   [15] E_tot0  E_inc + E_el0, total energy without -TS (gx_fixed return)
 */

#include "gx.h"
#include <stddef.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

/* External LP64 BLAS/LAPACK (32-bit Fortran INTEGER, trailing hidden character
 * lengths for gfortran-style character arguments). */
extern void dpotrf_(char*,int*,double*,int*,int*,size_t);
extern void dsygst_(int*,char*,int*,double*,int*,double*,int*,int*,size_t);
extern void dsyevd_(char*,char*,int*,double*,int*,double*,double*,int*,int*,int*,int*,size_t,size_t);
extern void dtrsm_(char*,char*,char*,char*,int*,int*,double*,double*,int*,double*,int*,size_t,size_t,size_t,size_t);
extern void dgemm_(const char *transa, const char *transb, int *m, int *n,
                   int *k, const double *alpha, const double *a, int *lda,
                   const double *b, int *ldb, const double *beta, double *c,
                   int *ldc, size_t transa_len, size_t transb_len);
extern void dgesv_(int *n, int *nrhs, double *a, int *lda, int *ipiv,
                   double *b, int *ldb, int *info);

#define GX_KB 3.166808578545117e-6   /* Eh/K, spec 4.17.1 */
#define GX_ETOL 1e-11               /* Eh, prompt dual threshold */
static _Thread_local int tight;
static _Thread_local const double *continuation;
static _Thread_local int guess_size;
void gx_guess(int n,const double *P){guess_size=n;continuation=P;}
void gx_tight(int flag){tight=flag;}
#define GX_RTOL (tight?1e-13:1e-9)                /* RMS Fock residual, prompt dual threshold */
#define GX_MAXIT 250                /* spec 4.17 */
#define GX_DAMP 0.2                 /* spec 4.17: iterations 2,3 */
#define GX_DIIS_SWITCH_E 1e-12      /* spec 4.17 early DIIS switch */
#define GX_NEWTON_TOL (tight?2e-14:1.4901161193847656e-8) /* sqrt(eps), spec 4.17.1 */
#define GX_SQRT_TINY 1.4901161193847656e-154 /* sqrt(DBL_MIN), spec 4.17.1 */

typedef struct {
    double inc, h, iso, aes, x, spin, disp;
    double bare;   /* H + iso + aes + x + spin + disp */
    double total;  /* inc + bare */
} GxEval;

/* Evaluate all density-dependent terms at a fixed state and build the complete
 * accumulative Fock matrix in F (which is zeroed here). */
static int gx_eval_state(const G *g, const double *P, const double *qs,
                         const double *qa, const double *d, const double *quad,
                         double *F, GxEval *ev,
                         double *vs, double *va, double *vd, double *vq)
{
    int n = g->n, m = g->m, s = g->s;
    size_t mm = (size_t)m * (size_t)m;

    memset(vs, 0, (size_t)s * sizeof(double));
    memset(va, 0, (size_t)n * sizeof(double));
    memset(vd, 0, (size_t)3 * (size_t)n * sizeof(double));
    memset(vq, 0, (size_t)6 * (size_t)n * sizeof(double));
    memset(F, 0, mm * sizeof(double));

    /* Downstream potentials/F are accumulative; zero buffers above. */
    double e_iso = electro(g, qs, vs);
    double e_x = exchange(g, P, qs, F, vs);
    double e_aes = aes(g, qa, d, quad, va, vd, vq);
    double e_disp = disp(g, qa, va);

    if (!isfinite(e_iso) || !isfinite(e_x) ||
        !isfinite(e_aes) || !isfinite(e_disp))
        return 1;

    double e_h = 0.0;
    for (size_t idx = 0; idx < mm; ++idx)
        e_h += g->H[idx] * P[idx];

    /* Start F with the exchange F_x already accumulated, then add H. */
    for (size_t idx = 0; idx < mm; ++idx)
        F[idx] += g->H[idx];

    /* Charge/shell potentials and dipole/quadrupole potentials:
     * F_ij += -1/2 (V_i + V_j) S_ij
     *         -1/2 [G_ij + G_ji],
     * G_ij = vd(A_i).D_ij + vq(A_i).Q_ij. */
    for (int i = 0; i < m; ++i) {
        int si = g->shell[i];
        int ai = g->atom[si];
        double vi = vs[si] + va[ai];
        for (int j = 0; j < m; ++j) {
            int sj = g->shell[j];
            int aj = g->atom[sj];
            double vj = vs[sj] + va[aj];
            size_t ij = (size_t)i * (size_t)m + (size_t)j;
            size_t ji = (size_t)j * (size_t)m + (size_t)i;
            double gij = 0.0, gji = 0.0;
            for (int x = 0; x < 3; ++x) {
                gij += vd[3 * ai + x] * g->D[(size_t)x * mm + ij];
                gji += vd[3 * aj + x] * g->D[(size_t)x * mm + ji];
            }
            for (int c = 0; c < 6; ++c) {
                gij += vq[6 * ai + c] * g->Q[(size_t)c * mm + ij];
                gji += vq[6 * aj + c] * g->Q[(size_t)c * mm + ji];
            }
            F[ij] += -0.5 * (vi + vj) * g->S[ij] - 0.5 * (gij + gji);
        }
    }

    double inc = 0.0;
    for (int a = 0; a < n; ++a) {
        int z = g->z[a];
        if (z < 1 || z > 103) return 1;
        inc += elem[z].increment;
    }

    ev->inc = inc;
    ev->h = e_h;
    ev->iso = e_iso;
    ev->aes = e_aes;
    ev->x = e_x;
    ev->spin = 0.0; /* closed shell */
    ev->disp = e_disp;
    ev->bare = e_h + e_iso + e_aes + e_x + e_disp;
    ev->total = inc + ev->bare;
    return 0;
}

/* Mulliken shell charges qs[s] = n0_s - sum_{mu in s} (P S)_{mu mu}, atomic
 * charges qa[A], and atomic negative-electron dipole and traceless quadrupole moments. */
static int gx_analyze(const G *g, const double *P, double *qs, double *qa,
                      double *d, double *quad)
{
    int n = g->n, m = g->m, s = g->s;
    size_t mm = (size_t)m * (size_t)m;

    memset(qs, 0, (size_t)s * sizeof(double));
    memset(d, 0, (size_t)3 * (size_t)n * sizeof(double));
    memset(quad, 0, (size_t)6 * (size_t)n * sizeof(double));

    for (int mu = 0; mu < m; ++mu) {
        const double *Pr = P + (size_t)mu * (size_t)m;
        const double *Sr = g->S + (size_t)mu * (size_t)m;
        double pop = 0.0;
        for (int nu = 0; nu < m; ++nu)
            pop += Pr[nu] * Sr[nu];
        int sh = g->shell[mu];
        qs[sh] += pop;
        int a = g->atom[sh];

        for (int x = 0; x < 3; ++x) {
            const double *Dr = g->D + (size_t)x * mm + (size_t)mu * (size_t)m;
            double sum = 0.0;
            for (int nu = 0; nu < m; ++nu)
                sum += Pr[nu] * Dr[nu];
            d[3 * a + x] -= sum;
        }
        for (int c = 0; c < 6; ++c) {
            const double *Qr = g->Q + (size_t)c * mm + (size_t)mu * (size_t)m;
            double sum = 0.0;
            for (int nu = 0; nu < m; ++nu)
                sum += Pr[nu] * Qr[nu];
            quad[6 * a + c] -= sum;
        }
    }

    for (int t = 0; t < s; ++t)
        qs[t] = SHELL(g, t).refocc - qs[t];

    memset(qa, 0, (size_t)n * sizeof(double));
    for (int t = 0; t < s; ++t)
        qa[g->atom[t]] += qs[t];
    return 0;
}

/* The overlap factor is immutable during the SCF. LAPACK lower storage. */
static int gx_diag(const G*g,const double*F,double*A,double*L,double**work,int*lw,double*w,double*C){
 int m=g->m,li=3+5*m,iw[3+5*m],type=1,info;
 double one=1;
 for(int j=0;j<m;j++)for(int i=j;i<m;i++)A[i+j*m]=.5*(F[i*m+j]+F[j*m+i]);
 dsygst_(&type,"L",&m,A,&m,L,&m,&info,1);
 if(info)return 1;
 dsyevd_("V","L",&m,A,&m,w,*work,lw,iw,&li,&info,1,1);
 if(info)return 1;
 dtrsm_("L","L","T","N",&m,&m,&one,L,&m,A,&m,1,1,1,1);
 for(int i=0;i<m;i++)for(int j=0;j<m;j++)C[i*m+j]=A[i+j*m];
 return 0;
}

/* Closed-shell density P = C diag(occ) C^T through dgemm_. */
static int gx_form_density(int m, const double *C, const double *occ,
                           double *ccol, double *cwcol, double *Pcol,
                           double *P)
{
    for (int k = 0; k < m; ++k) {
        for (int i = 0; i < m; ++i) {
            double v = C[(size_t)i * (size_t)m + (size_t)k];
            ccol[(size_t)i + (size_t)m * (size_t)k] = v;
            cwcol[(size_t)i + (size_t)m * (size_t)k] = v * occ[k];
        }
    }
    double one = 1.0, zero = 0.0;
    int mm = m;
    dgemm_("N", "T", &mm, &mm, &mm, &one, cwcol, &mm, ccol, &mm,
           &zero, Pcol, &mm, (size_t)1, (size_t)1);
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) {
            size_t ij = (size_t)i * (size_t)m + (size_t)j;
            P[ij] = 0.5 * (Pcol[(size_t)i + (size_t)m * (size_t)j] +
                           Pcol[(size_t)j + (size_t)m * (size_t)i]);
        }
    }
    return 0;
}

/* Closed-shell occupations (0..2 per spatial orbital), Fermi filling and -TS.
 * At finite temperature follows spec 4.17.1: each electron spin uses the
 * integer target h (nearest integer to N/2) with tblite's Newton iteration. */
static int gx_fill_occ(double N, double kt, const double *eps, int m,
                       double *occ, double *ts_out)
{
    double *os = (double *)malloc((size_t)m * sizeof(double));
    if (!os) return 1;
    memset(occ, 0, (size_t)m * sizeof(double));
    memset(os, 0, (size_t)m * sizeof(double));

    double nel = 0.5 * N; /* per electron spin */
    if (nel < 0.0) nel = 0.0;
    if (nel > (double)m) nel = (double)m;

    int k = (int)floor(nel);
    double frac = nel - (double)k;
    if (k < 0) { k = 0; frac = 0.0; }
    if (k > m) { k = m; frac = 0.0; }

    if (kt <= 0.0) {
        for (int i = 0; i < k && i < m; ++i) occ[i] = 2.0;
        if (k < m) occ[k] = 2.0 * frac;
        *ts_out = 0.0;
        free(os);
        return 0;
    }

    /* Aufbau pass fixes the target integer h. */
    int h = k;
    if (frac > 0.5) h = k + 1;
    if (h < 0) h = 0;
    if (h > m) h = m;

    if (h == 0) {
        for (int i = 0; i < k && i < m; ++i) os[i] = 1.0;
        if (k < m) os[k] = frac;
    } else {
        double target = (double)h;
        int idx_h = h - 1;
        int idx_next = (h + 1 <= m) ? (h) : (m - 1);
        double ef = 0.5 * (eps[idx_h] + eps[idx_next]);

        for (int step = 0; step < 200; ++step) {
            double sumf = 0.0, sumdf = 0.0;
            for (int i = 0; i < m; ++i) {
                double x = (eps[i] - ef) / kt;
                if (x < 50.0) {
                    double ex = exp(x);
                    double one = 1.0 + ex;
                    double f = 1.0 / one;
                    double df = ex / (kt * one * one);
                    os[i] = f;
                    sumf += f;
                    sumdf += df;
                } else {
                    os[i] = 0.0;
                }
            }
            double diff = target - sumf;
            if (sumdf > GX_SQRT_TINY) ef += diff / sumdf;
            if (fabs(diff) <= GX_NEWTON_TOL) break;
        }
    }

    double ent = 0.0;
    for (int i = 0; i < m; ++i) {
        double f = os[i];
        if (f < 0.0) f = 0.0;
        if (f > 1.0) f = 1.0;
        occ[i] = 2.0 * f;
        if (f > 0.0 && f < 1.0) {
            double g = 1.0 - f;
            ent += f * log(f) + g * log(g);
        }
    }
    *ts_out = 2.0 * kt * ent; /* both electron spins, <= 0 */
    free(os);
    return 0;
}

/* One pass of fixed-P energy and complete Fock matrix (no entropy, no SCF setup).
 * Exported for analytic gradients. */
double gx_fixed(const G *g, const double *P, double *F, double *terms)
{
    if (!g || !P || g->n <= 0 || g->m <= 0 || g->s <= 0) return NAN;
    int n = g->n, m = g->m, s = g->s;
    size_t mm = (size_t)m * (size_t)m;

    if (!g->z || !g->x || !g->atom || !g->loc || !g->ao || !g->shell ||
        !g->S || !g->D || !g->Q || !g->H)
        return NAN;

    double *Ftmp = NULL;
    if (!F) {
        Ftmp = (double *)malloc(mm * sizeof(double));
        if (!Ftmp) return NAN;
        F = Ftmp;
    }

    double *qs = (double *)calloc((size_t)s, sizeof(double));
    double *qa = (double *)calloc((size_t)n, sizeof(double));
    double *d = (double *)calloc((size_t)3 * (size_t)n, sizeof(double));
    double *quad = (double *)calloc((size_t)6 * (size_t)n, sizeof(double));
    double *vs = (double *)calloc((size_t)s, sizeof(double));
    double *va = (double *)calloc((size_t)n, sizeof(double));
    double *vd = (double *)calloc((size_t)3 * (size_t)n, sizeof(double));
    double *vq = (double *)calloc((size_t)6 * (size_t)n, sizeof(double));

    double ret = NAN;
    if (!qs || !qa || !d || !quad || !vs || !va || !vd || !vq)
        goto done;

    if (gx_analyze(g, P, qs, qa, d, quad) != 0) goto done;

    GxEval ev;
    if (gx_eval_state(g, P, qs, qa, d, quad, F, &ev,
                      vs, va, vd, vq) != 0)
        goto done;

    if (terms) {
        terms[0] = ev.inc;
        terms[1] = ev.h;
        terms[2] = ev.iso;
        terms[3] = ev.aes;
        terms[4] = ev.x;
        terms[5] = ev.spin;
        terms[6] = ev.disp;
        terms[7] = 0.0;
        terms[8] = ev.bare;
        terms[9] = ev.bare;
        terms[10] = ev.total;
        terms[11] = 0.0;
        terms[12] = 0.0;
        terms[13] = 0.0;
        terms[14] = 1.0;
        terms[15] = ev.total;
    }
    ret = ev.total;

done:
    free(qs); free(qa); free(d); free(quad);
    free(vs); free(va); free(vd); free(vq);
    free(Ftmp);
    return ret;
}

extern void gx_excache(int);
extern void gx_aescache(int);
extern void dcache(const G*);
int scf(G *g, double charge, double temp, double *energy, double *C,
        double *eps, double *occ, double *terms)
{
    if (!g || !g->z || !g->x || g->n <= 0 || g->m <= 0 || g->s <= 0)
        return 1;

    /* Setup when not already prepared by basis()/integrals(). */
    int need_basis = !g->atom || !g->loc || !g->ao || !g->shell ||
                     !g->q || !g->cn || !g->bc || !g->co || !g->hc;
    if (need_basis) {
        int rc = basis(g, charge);
        if (rc != 0) return rc;
    }
    int need_int = !g->S || !g->D || !g->Q || !g->H;
    if (need_int) {
        int rc = integrals(g);
        if (rc != 0) return rc;
    }
    if (!g->atom || !g->loc || !g->ao || !g->shell ||
        !g->S || !g->D || !g->Q || !g->H)
        return 1;

    int n = g->n, m = g->m, s = g->s;
    size_t mm = (size_t)m * (size_t)m;

    for (int a = 0; a < n; ++a) {
        if (g->z[a] < 1 || g->z[a] > 103) return 1;
    }

    double N = 0.0;
    for (int t = 0; t < s; ++t)
        N += SHELL(g, t).refocc;
    N -= charge;
    if (!isfinite(N) || N < -1e-8 || N > 2.0 * (double)m + 1e-8)
        return 1;
    if (N < 0.0) N = 0.0;
    if (N > 2.0 * (double)m) N = 2.0 * (double)m;

    int rc = 1;
    gx_excache(m);gx_aescache(n);dcache(g);
    double *Fcur = NULL, *Fnext = NULL, *Fmix = NULL, *Fmixprev = NULL;
    double *rtmp = NULL, *Fhist = NULL, *Rhist = NULL;
    double *P = NULL, *Cmat = NULL, *Eigv = NULL, *Occv = NULL;
    double *Acol = NULL, *Bcol = NULL, *ccol = NULL, *cwcol = NULL, *Pcol = NULL;
    double *qs = NULL, *qa = NULL, *d = NULL, *quad = NULL;
    double *vs = NULL, *va = NULL, *vd = NULL, *vq = NULL;
    double *n0 = NULL;
    double *work = NULL;
    int lwork = 0;

    Fcur = (double *)calloc(mm, sizeof(double));
    Fnext = (double *)calloc(mm, sizeof(double));
    Fmix = (double *)calloc(mm, sizeof(double));
    Fmixprev = (double *)calloc(mm, sizeof(double));
    rtmp = (double *)calloc(mm, sizeof(double));
    Fhist = (double *)calloc((size_t)7 * mm, sizeof(double));
    Rhist = (double *)calloc((size_t)7 * mm, sizeof(double));
    P = (double *)calloc(mm, sizeof(double));
    Cmat = (double *)calloc(mm, sizeof(double));
    Eigv = (double *)calloc((size_t)m, sizeof(double));
    Occv = (double *)calloc((size_t)m, sizeof(double));
    Acol = (double *)calloc(mm, sizeof(double));
    Bcol = (double *)calloc(mm, sizeof(double));
    ccol = (double *)calloc(mm, sizeof(double));
    cwcol = (double *)calloc(mm, sizeof(double));
    Pcol = (double *)calloc(mm, sizeof(double));
    qs = (double *)calloc((size_t)s, sizeof(double));
    qa = (double *)calloc((size_t)n, sizeof(double));
    d = (double *)calloc((size_t)3 * (size_t)n, sizeof(double));
    quad = (double *)calloc((size_t)6 * (size_t)n, sizeof(double));
    vs = (double *)calloc((size_t)s, sizeof(double));
    va = (double *)calloc((size_t)n, sizeof(double));
    vd = (double *)calloc((size_t)3 * (size_t)n, sizeof(double));
    vq = (double *)calloc((size_t)6 * (size_t)n, sizeof(double));
    n0 = (double *)calloc((size_t)n, sizeof(double));

    if (!Fcur || !Fnext || !Fmix || !Fmixprev || !rtmp || !Fhist || !Rhist ||
        !P || !Cmat || !Eigv || !Occv || !Acol || !Bcol ||
        !ccol || !cwcol || !Pcol || !qs || !qa || !d || !quad ||
        !vs || !va || !vd || !vq || !n0)
        goto done;

    /* EEQ-BC start guess: partition atomic g->q into reference shell charges,
     * zero density and zero multipoles. */
    for (int t = 0; t < s; ++t)
        n0[g->atom[t]] += SHELL(g, t).refocc;
    for (int t = 0; t < s; ++t) {
        int a = g->atom[t];
        double qatom = g->q ? g->q[a] : 0.0;
        double n0a = n0[a];
        qs[t] = (n0a != 0.0) ? (SHELL(g, t).refocc / n0a) * qatom : 0.0;
    }
    memset(qa, 0, (size_t)n * sizeof(double));
    for (int t = 0; t < s; ++t)
        qa[g->atom[t]] += qs[t];
    /* P, d, quad are zero from calloc. */
    if(continuation && guess_size==m){memcpy(P,continuation,mm*sizeof(double));gx_analyze(g,P,qs,qa,d,quad);}

    double kt = (temp > 0.0) ? temp * GX_KB : 0.0;

    GxEval ev;
    if (gx_eval_state(g, P, qs, qa, d, quad, Fcur, &ev,
                      vs, va, vd, vq) != 0)
        goto done;

    double Eprev = 0.0, Elast = 0.0, dE_last = 0.0, rms_last = 0.0;
    double ts_last = 0.0;
    memcpy(Bcol,g->S,mm*sizeof(double));
    int info=0;
    dpotrf_("L",&m,Bcol,&m,&info,1);
    if(info)goto done;
    lwork=1+6*m+2*m*m;
    work=malloc((size_t)lwork*sizeof(double));
    if(!work)goto done;
    int niter = 0, converged = 0, eflag = 0, rflag = 0;
    int diis_stage = 0, hist_head = 0, hist_count = 0;

    for (int it = 1; it <= GX_MAXIT; ++it) {
        double rms = 0.0;

        if (it == 1) {
            memcpy(Fmix, Fcur, mm * sizeof(double));
            rms = 0.0;
        } else {
            for (size_t idx = 0; idx < mm; ++idx)
                rtmp[idx] = Fcur[idx] - Fmixprev[idx];
            double ss = 0.0;
            for (size_t idx = 0; idx < mm; ++idx)
                ss += rtmp[idx] * rtmp[idx];
            rms = sqrt(ss / (double)mm);

            if (it >= 3) {
                int slot;
                if (hist_count < 7) {
                    slot = (hist_head + hist_count) % 7;
                    ++hist_count;
                } else {
                    slot = hist_head;
                    hist_head = (hist_head + 1) % 7;
                }
                memcpy(Fhist + (size_t)slot * mm, Fcur, mm * sizeof(double));
                memcpy(Rhist + (size_t)slot * mm, rtmp, mm * sizeof(double));
            }

            if (diis_stage && it >= 3 && hist_count > 0) {
                int nd = hist_count;
                int nsys = nd + 1; /* <= 8 */
                double A[64], b[8];
                int ipiv[8];
                memset(A, 0, sizeof(A));
                memset(b, 0, sizeof(b));

                for (int ii = 0; ii < nd; ++ii) {
                    int si = (hist_head + ii) % 7;
                    const double *ri = Rhist + (size_t)si * mm;
                    for (int jj = 0; jj < nd; ++jj) {
                        int sj = (hist_head + jj) % 7;
                        const double *rj = Rhist + (size_t)sj * mm;
                        double dot = 0.0;
                        for (size_t idx = 0; idx < mm; ++idx)
                            dot += ri[idx] * rj[idx];
                        A[ii + nsys * jj] = dot;
                    }
                }
                for (int ii = 0; ii < nd; ++ii) {
                    A[ii + nsys * nd] = 1.0;
                    A[nd + nsys * ii] = 1.0;
                }
                A[nd + nsys * nd] = 0.0;
                b[nd] = 1.0;

                int nsys_i = nsys, nrhs = 1, info = 0;
                dgesv_(&nsys_i, &nrhs, A, &nsys_i, ipiv, b, &nsys_i, &info);
                int ok = (info == 0);
                if (ok) {
                    for (int ii = 0; ii < nd; ++ii) {
                        if (!isfinite(b[ii])) { ok = 0; break; }
                    }
                }
                if (ok) {
                    memset(Fmix, 0, mm * sizeof(double));
                    for (int ii = 0; ii < nd; ++ii) {
                        double c = b[ii];
                        if (c == 0.0) continue;
                        int si = (hist_head + ii) % 7;
                        const double *Fj = Fhist + (size_t)si * mm;
                        for (size_t idx = 0; idx < mm; ++idx)
                            Fmix[idx] += c * Fj[idx];
                    }
                } else {
                    /* Fallback to damping if the bordered DIIS system is singular. */
                    for (size_t idx = 0; idx < mm; ++idx)
                        Fmix[idx] = Fmixprev[idx] +
                                    GX_DAMP * (Fcur[idx] - Fmixprev[idx]);
                }
            } else {
                for (size_t idx = 0; idx < mm; ++idx)
                    Fmix[idx] = Fmixprev[idx] +
                                GX_DAMP * (Fcur[idx] - Fmixprev[idx]);
            }
        }
        memcpy(Fmixprev, Fmix, mm * sizeof(double));

        if (gx_diag(g, Fmix, Acol, Bcol, &work, &lwork, Eigv, Cmat) != 0)
            goto done;

        double ts = 0.0;
        if (gx_fill_occ(N, kt, Eigv, m, Occv, &ts) != 0)
            goto done;
        ts_last = ts;

        gx_form_density(m, Cmat, Occv, ccol, cwcol, Pcol, P);
        gx_analyze(g, P, qs, qa, d, quad);

        if (gx_eval_state(g, P, qs, qa, d, quad, Fnext, &ev,
                          vs, va, vd, vq) != 0)
            goto done;

        double Ek = ev.total + ts;
        double de = fabs(Ek - Eprev);
        Elast = Ek;
        dE_last = de;
        rms_last = rms;
        niter = it;

        eflag = de < GX_ETOL;
        rflag = it > 1 && rms < GX_RTOL;
        if (eflag && rflag) converged = 1;

        if ((it + 1) >= 4 || de < GX_DIIS_SWITCH_E) diis_stage = 1;
        Eprev = Ek;

        if (converged) break;

        double *tmp = Fcur;
        Fcur = Fnext;
        Fnext = tmp;
    }

    if (energy) *energy = Elast;
    if (C) memcpy(C, Cmat, mm * sizeof(double));
    if (eps) memcpy(eps, Eigv, (size_t)m * sizeof(double));
    if (occ) memcpy(occ, Occv, (size_t)m * sizeof(double));

    if (terms) {
        terms[0] = ev.inc;
        terms[1] = ev.h;
        terms[2] = ev.iso;
        terms[3] = ev.aes;
        terms[4] = ev.x;
        terms[5] = ev.spin;
        terms[6] = ev.disp;
        terms[7] = ts_last;
        terms[8] = ev.bare;
        terms[9] = ev.bare + ts_last;
        terms[10] = Elast;
        terms[11] = dE_last;
        terms[12] = rms_last;
        terms[13] = (double)niter;
        terms[14] = converged ? 1.0 : 0.0;
        terms[15] = ev.total;
    }

    rc = converged ? 0 : 1;

done:
    gx_excache(0);gx_aescache(0);dcache(NULL);
    free(Fcur); free(Fnext); free(Fmix); free(Fmixprev);
    free(rtmp); free(Fhist); free(Rhist);
    free(P); free(Cmat); free(Eigv); free(Occv);
    free(Acol); free(Bcol); free(ccol); free(cwcol); free(Pcol);
    free(qs); free(qa); free(d); free(quad);
    free(vs); free(va); free(vd); free(vq);
    free(n0); free(work);
    return rc;
}
int gx_is_tight(void) { return tight; }
