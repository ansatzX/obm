// SPDX-License-Identifier: LGPL-3.0-or-later
//
// Independent pure C11 implementation of the g-xTB Mulliken-approximated
// range-separated exchange (MFX, spec section 4.13), the bond-order correction
// (spec section 4.13.1) and the Mulliken-form onsite exchange with
// charge-dependent integrals (spec section 4.14).
//
// Formula source: public LGPL-3.0-or-later axtb Rust reference
// (ax/exchange.rs, ax/model.rs, ax/coulomb.rs) and docs/gxtb-v2.0.1-spec.md;
// global exchange constants follow axtb 2.0.1.  Geometry x is in bohr;
// gx.h vd() returns the D3 pair radius in Angstrom.  All F and vs updates are
// additive.

#include "gx.h"
#include "response.h"
static _Thread_local double *excache;
static _Thread_local int exvalid;
void gx_excache(int m){
 free(excache);excache=m?malloc(3ull*m*m*sizeof(double)):NULL;exvalid=0;
}

#define EX_AATOAU 1.8897261246204404   /* Angstrom -> bohr, mctc-lib value */
#define EX_SQRTPI 1.772453850905516

/* axtb 2.0.1 exchange */


/* General average 2^(xi-1) (x y)^(xi/2) / (x + y)^(xi-1). */
static double ex_general_average(double x, double y, double xi)
{
    if (x == 0.0 || y == 0.0)
        return 0.0;
    return pow(x * y, xi * 0.5) * pow(2.0 / (x + y), xi - 1.0);
}

/* Row-major n x n matrix product c = a b (c must not alias a or b). */
#include "blas.h"
static void ex_matmul(int n,const double*a,const double*b,double*c){mmul(n,0,0,a,b,c,0);}

/* Packed (l,l') index of ONECX: ss sp sd sf pp pd pf dd df ff. */
static int ex_spin_index(int la, int lb)
{
    static const int indx[16] = {
        1, 2, 3, 4,
        2, 5, 6, 7,
        3, 6, 8, 9,
        4, 7, 9, 10
    };
    return indx[la * 4 + lb] - 1;
}

/* Shared D3 pair radius Rbar_AB (bohr variable of the ax model). */
static double ex_rbar(const G *g, int ia, int ib)
{
    int za = g->z[ia], zb = g->z[ib];
    double sa = elem[za].rvdw_scale, sb = elem[zb].rvdw_scale;
    return 0.5 * (sa + sb) * (vd(za, zb) * EX_AATOAU);
}

/* Exchange-kernel R0_AB = Rbar_AB * aatoau (bohr). */
static double ex_r0(const G *g, int ia, int ib)
{
    return ex_rbar(g, ia, ib) * EX_AATOAU;
}

/* MFX kernel (frscale + lrscale erf(omega R)) / (R + exp(-kappa R)/(eta g)). */
static double ex_mfx_kernel(double r, double kap, double etag)
{
    double rp = (EX_GEXP == 1.0) ? r : pow(r, EX_GEXP);
    double num = EX_FRSCALE + EX_LRSCALE * erf(EX_OMEGA * r);
    double damp = exp(-kap * rp);
    double den = r + damp / etag;
    return num / den;
}

static void *ex_alloc(size_t count, size_t size)
{
    if (count == 0)
        count = 1;
    return calloc(count, size);
}

double exchange(const G *g, const double *P, const double *qs, double *F, double *vs)
{
    if (!g || !P || !qs || !F || !vs)
        return 0.0;

    int nao = g->m, nsh = g->s, nat = g->n;
    if (nao <= 0 || nsh <= 0 || nat <= 0 || !g->S || !g->x || !g->z)
        return 0.0;

    size_t nn = (size_t)nao * (size_t)nao;
    size_t nss = (size_t)nsh * (size_t)nsh;
    size_t nat2 = (size_t)nat * (size_t)nat;

    int *lsh = NULL, *ao_shell = NULL, *ao_atom = NULL, *ao_l = NULL;
    int *atom_start = NULL, *atom_end = NULL;
    double *gx_sh = NULL, *kbo = NULL, *gx = NULL, *lam0 = NULL, *kq = NULL;
    double *k1 = NULL, *f = NULL, *rcoef = NULL;
    double *ps = NULL, *sps = NULL, *b = NULL, *x = NULL, *tmp = NULL;
    double *v = NULL, *y2 = NULL, *y3 = NULL, *dlam = NULL, *dr = NULL;
    double energy = 0.0;
    int ok = 0;

    lsh = (int *)malloc((size_t)nsh * sizeof(int));
    ao_shell = (int *)malloc((size_t)nao * sizeof(int));
    ao_atom = (int *)malloc((size_t)nao * sizeof(int));
    ao_l = (int *)malloc((size_t)nao * sizeof(int));
    atom_start = (int *)malloc((size_t)nat * sizeof(int));
    atom_end = (int *)malloc((size_t)nat * sizeof(int));
    gx_sh = (double *)ex_alloc(nss, sizeof(double));
    kbo = (double *)ex_alloc(nat2, sizeof(double));
    gx = (double *)ex_alloc(nn, sizeof(double));
    lam0 = (double *)ex_alloc(nn, sizeof(double));
    kq = (double *)ex_alloc((size_t)nao, sizeof(double));
    k1 = (double *)ex_alloc(nn, sizeof(double));
    f = (double *)ex_alloc((size_t)nao, sizeof(double));
    rcoef = (double *)ex_alloc((size_t)nao, sizeof(double));
    ps = (double *)ex_alloc(nn, sizeof(double));
    sps = (double *)ex_alloc(nn, sizeof(double));
    b = (double *)ex_alloc(nn, sizeof(double));
    x = (double *)ex_alloc(nn, sizeof(double));
    tmp = (double *)ex_alloc(nn, sizeof(double));
    v = (double *)ex_alloc((size_t)nsh, sizeof(double));
    y2 = (double *)ex_alloc((size_t)nao, sizeof(double));
    y3 = (double *)ex_alloc((size_t)nao, sizeof(double));

    if (!lsh || !ao_shell || !ao_atom || !ao_l || !atom_start || !atom_end ||
        !gx_sh || !kbo || !gx || !lam0 || !kq || !k1 || !f || !rcoef ||
        !ps || !sps || !b || !x || !tmp || !v || !y2 || !y3)
        goto done;

    for (int i = 0; i < nao; ++i)
        ao_shell[i] = -1;
    for (int a = 0; a < nat; ++a) {
        atom_start[a] = -1;
        atom_end[a] = -1;
    }

    /* Shell and AO bookkeeping. */
    for (int t = 0; t < nsh; ++t) {
        int a0 = g->ao[t];
        int a1 = (t + 1 < nsh) ? g->ao[t + 1] : nao;
        int ia = g->atom[t];
        if (!g->z || ia < 0 || ia >= nat || a0 < 0 || a0 > nao || a1 < a0 || a1 > nao)
            goto done;
        int l = SHELL(g, t).l;
        if (l < 0 || l > 3)
            goto done;
        lsh[t] = l;
        for (int i = a0; i < a1; ++i) {
            ao_shell[i] = t;
            ao_atom[i] = ia;
            ao_l[i] = l;
        }
    }
    for (int i = 0; i < nao; ++i) {
        if (ao_shell[i] < 0)
            goto done;
        int ia = ao_atom[i];
        if (atom_start[ia] < 0)
            atom_start[ia] = i;
        atom_end[ia] = i + 1;
    }

    int maxblock = 1;
    for (int a = 0; a < nat; ++a) {
        if (atom_start[a] >= 0) {
            int sz = atom_end[a] - atom_start[a];
            if (sz > maxblock)
                maxblock = sz;
        }
    }
    dlam = (double *)ex_alloc((size_t)maxblock * (size_t)maxblock, sizeof(double));
    dr = (double *)ex_alloc((size_t)maxblock, sizeof(double));
    if (!dlam || !dr)
        goto done;

    if(excache&&exvalid){
    memcpy(k1,excache,nn*sizeof(double));
    memcpy(gx,excache+nn,nn*sizeof(double));
    memcpy(lam0,excache+2*nn,nn*sizeof(double));
    for(int i=0;i<nao;i++)kq[i]=ex_kq[ao_l[i]];
    }else{
    /* MFX shell-pair kernels. */
    for (int i = 0; i < nsh; ++i) {
        int ia = g->atom[i];
        int za = g->z[ia];
        int li = lsh[i];
        int ish = g->loc[i];
        double ui = elem[za].sh[ish].lgam_fx * elem[za].gam;
        double xii = elem[za].sh[ish].avg_exp_fx;
        double gi = ex_offdiag[li];

        for (int j = i; j < nsh; ++j) {
            int ja = g->atom[j];
            int zb = g->z[ja];
            int lj = lsh[j];
            int jsh = g->loc[j];
            double uj = elem[zb].sh[jsh].lgam_fx * elem[zb].gam;
            double xij = elem[zb].sh[jsh].avg_exp_fx;
            double gj = ex_offdiag[lj];
            double xi = (xii > xij) ? xii : xij;
            double eta = ex_general_average(ui, uj, xi);
            double gfac = (i == j) ? EX_ONDIAG : sqrt(gi * gj);
            double r = (ia == ja) ? 0.0 : dist(g->x, ia, ja);
            double kap = 0.0;
            if (ia != ja)
                kap = EX_HUBBARD_EXP + EX_HUBBARD_EXP_R0 * ex_r0(g, ia, ja);
            double val = ex_mfx_kernel(r, kap, eta * gfac);
            gx_sh[(size_t)i * nsh + j] = val;
            gx_sh[(size_t)j * nsh + i] = val;
        }
    }

    /* Bond-order correction kernel. */
    for (int i = 0; i < nat; ++i) {
        int zi = g->z[i];
        double ci = fabs(elem[zi].cscale);
        double ri = elem[zi].crad;
        for (int j = 0; j < i; ++j) {
            int zj = g->z[j];
            double cj = fabs(elem[zj].cscale);
            double rj = elem[zj].crad;
            double cbar = 0.5*(ci+cj);
            double rbar = sqrt(ri*rj);
            double r0 = ex_r0(g, i, j);
            double r = dist(g->x, i, j);
            double arg = -(r - rbar) * EX_AATOAU / r0;
            double val = -cbar * 0.5 * (1.0 + erf(arg));
            kbo[(size_t)i * nat + j] = val;
            kbo[(size_t)j * nat + i] = val;
        }
    }

    /* Expand shell/atom kernels to AO matrices. */
    for (int m = 0; m < nao; ++m) {
        int sm = ao_shell[m];
        int am = ao_atom[m];
        int lm = ao_l[m];
        int za = g->z[am];
        kq[m] = ex_kq[lm];
        for (int k = 0; k < nao; ++k) {
            size_t mk = (size_t)m * nao + k;
            int sk = ao_shell[k];
            int ak = ao_atom[k];
            int lk = ao_l[k];
            double gv = gx_sh[(size_t)sm * nsh + sk];
            double kv = kbo[(size_t)am * nat + ak];
            gx[mk] = gv;
            k1[mk] = -0.125 * gv + 0.5 * kv;
            if (am == ak)
                lam0[mk] = EX_FRSCALE_ONSITE * ONECX[za - 1][ex_spin_index(lm, lk)];
            else
                lam0[mk] = 0.0;
        }
    }

    if(excache){
    memcpy(excache,k1,nn*sizeof(double));memcpy(excache+nn,gx,nn*sizeof(double));
    memcpy(excache+2*nn,lam0,nn*sizeof(double));exvalid=1;}}
    /* Shell-charge-dependent onsite factors. */
    for (int m = 0; m < nao; ++m) {
        f[m] = kq[m] * qs[ao_shell[m]];
    }
    for (int m = 0; m < nao; ++m) {
        int l = ao_l[m];
        if (l >= 1)
            rcoef[m] = lam0[(size_t)m * nao + m] * (1.0 - f[m]) /
                       (2.0 * (2 * l + 1));
        else
            rcoef[m] = 0.0;
    }

    /* Products P S and S P S. */
    ex_matmul(nao, P, g->S, ps);
    ex_matmul(nao, g->S, ps, sps);

    if(capture){
    memcpy(capture->a,k1,nn*sizeof(double));
    for(size_t i=0;i<nn;i++)capture->b[i]=-.125*gx[i];
    memcpy(capture->ps,ps,nn*sizeof(double));memcpy(capture->sps,sps,nn*sizeof(double));
    memcpy(capture->q,qs,nsh*sizeof(double));
    for(int i=0;i<nat;i++)capture->first[i]=atom_start[i];
    capture->first[nat]=nao;
    }
    /* Dense part of the energy and of the intermediate matrices B and X. */
    energy = 0.0;
    for (int m = 0; m < nao; ++m) {
        for (int k = 0; k < nao; ++k) {
            size_t mk = (size_t)m * nao + k;
            size_t km = (size_t)k * nao + m;
            double a1 = k1[mk];
            double a2 = -0.125 * gx[mk];
            double pkm = ps[km];
            double t1 = ps[mk] * pkm;
            double t2 = P[mk] * sps[mk];
            energy += a1 * t1 + a2 * t2;
            b[mk] = a1 * pkm;
            x[mk] = a2 * P[mk];
        }
    }

    /* Atom blocks: onsite Lambda, same-shell r terms and shell potential dE/dq. */
    for (int a = 0; a < nat; ++a) {
        int i0 = atom_start[a], i1 = atom_end[a];
        if (i0 < 0)
            continue;
        int na = i1 - i0;
        memset(dlam, 0, (size_t)na * (size_t)na * sizeof(double));
        memset(dr, 0, (size_t)na * sizeof(double));

        for (int mm = 0; mm < na; ++mm) {
            int m = i0 + mm;
            int sm = ao_shell[m];
            size_t mmidx = (size_t)m * nao + m;
            double dpm = P[mmidx];
            double dspm = ps[mmidx];
            double y1m = 0.0, y2m = 0.0, y3m = 0.0;

            for (int kk = 0; kk < na; ++kk) {
                int k = i0 + kk;
                size_t mk = (size_t)m * nao + k;
                size_t kkidx = (size_t)k * nao + k;
                double l0 = lam0[mk];
                double lam = (l0 != 0.0) ? l0 * (1.0 - 0.5 * (f[m] + f[k])) : 0.0;
                int same = (ao_shell[k] == sm);
                double rr = same ? 0.25 * rcoef[m] : 0.0;
                double pkm = ps[(size_t)k * nao + m];
                double t1 = ps[mk] * pkm;
                double t2 = P[mk] * sps[mk];
                double t3 = ps[mk] * ps[mk];
                double a3 = -lam / 16.0;
                double a2 = rr + a3;

                energy += rr * t1 + a2 * t2 + a3 * t3;
                b[mk] += rr * pkm + a3 * ps[mk];
                x[mk] += a2 * P[mk];

                if (l0 != 0.0) {
                    y1m += lam * P[kkidx];
                    y2m += lam * ps[kkidx];
                    y3m += lam * sps[kkidx];
                    dlam[(size_t)mm * na + kk] =
                        -(t2 + t3 + dpm * sps[kkidx] + dspm * ps[kkidx]) / 16.0;
                }
                if (same)
                    dr[mm] += 0.25 * (t1 + t2);
            }
            energy -= (dpm * y3m + dspm * y2m) / 16.0;
            x[mmidx] -= y1m / 16.0;
            y2[m] = y2m;
            y3[m] = y3m;
        }

        for (int mm = 0; mm < na; ++mm) {
            int m = i0 + mm;
            int sm = ao_shell[m];
            for (int kk = 0; kk < na; ++kk) {
                int k = i0 + kk;
                size_t mk = (size_t)m * nao + k;
                double l0 = lam0[mk];
                if (l0 != 0.0) {
                    double dl_mk = dlam[(size_t)mm * na + kk];
                    double dl_km = dlam[(size_t)kk * na + mm];
                    v[sm] -= 0.5 * l0 * kq[m] * (dl_mk + dl_km);
                }
            }
            int l = ao_l[m];
            if (l >= 1) {
                v[sm] -= dr[mm] * lam0[(size_t)m * nao + m] * kq[m] /
                         (2.0 * (2 * l + 1));
            }
        }
    }

    /* Explicit Fock derivative dE/dP at fixed shell charges and kernels. */
    ex_matmul(nao, g->S, x, tmp);           /* tmp = S X */
    for (size_t i = 0; i < nn; ++i)
        b[i] += 0.5 * tmp[i];               /* b = Z = B + S X / 2 */
    ex_matmul(nao, b, g->S, tmp);           /* tmp = Z S */

    for (int m = 0; m < nao; ++m) {
        for (int k = 0; k < nao; ++k) {
            size_t mk = (size_t)m * nao + k;
            size_t km = (size_t)k * nao + m;
            x[mk] = tmp[mk] + tmp[km]
                    - 0.125 * gx[mk] * sps[mk]
                    - (y2[m] + y2[k]) * g->S[mk] / 16.0;
        }
    }

    for (int a = 0; a < nat; ++a) {
        int i0 = atom_start[a], i1 = atom_end[a];
        if (i0 < 0)
            continue;
        for (int m = i0; m < i1; ++m) {
            int sm = ao_shell[m];
            for (int k = i0; k < i1; ++k) {
                size_t mk = (size_t)m * nao + k;
                double l0 = lam0[mk];
                double lam = (l0 != 0.0) ? l0 * (1.0 - 0.5 * (f[m] + f[k])) : 0.0;
                double rr = (ao_shell[k] == sm) ? 0.25 * rcoef[m] : 0.0;
                x[mk] += (rr - lam / 16.0) * sps[mk];
            }
            x[(size_t)m * nao + m] -= y3[m] / 16.0;
        }
    }

    /* Accumulate into F and vs (callers own initial values). */
    for (size_t i = 0; i < nn; ++i)
        F[i] += x[i];
    for (int t = 0; t < nsh; ++t)
        vs[t] += v[t];

    ok = 1;

done:
    free(lsh); free(ao_shell); free(ao_atom); free(ao_l);
    free(atom_start); free(atom_end);
    free(gx_sh); free(kbo); free(gx); free(lam0); free(kq); free(k1);
    free(f); free(rcoef); free(ps); free(sps); free(b); free(x); free(tmp);
    free(v); free(y2); free(y3); free(dlam); free(dr);
    return ok ? energy : NAN;
}
#include "response_kernel.h"
