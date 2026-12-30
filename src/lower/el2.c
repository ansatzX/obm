// SPDX-License-Identifier: LGPL-3.0-or-later
//
// Independent pure-C11 implementation of the isotropic electrostatics
// (first through fourth order, including the self-consistent repulsion) and
// anisotropic electrostatics (AES) for the g-xTB model in gx.h.
//
// Formula sources / provenance:
//   - g-xTB 2.0.1 specification, spec.md sec. 4.4, 4.7-4.12 (and 4.9);
//   - public axtb reference (LGPL-3.0-or-later): ax/coulomb.rs, ax/repulsion.rs,
//     used as formula and sign-chain reference only; this file is an
//     independent C implementation;
//   - global constants from axtb 2.0.1.
//
// Conventions: positions g->x are in bohr; vd() returns the D3 pair radius in
// angstrom and is converted with AATOAA before applying the element scale.
// Shell charges qs are positive reference-minus-Mulliken charges
// (refocc - population), atomic charges qa are their atom sums.  All output
// potentials are accumulated (+=) into the caller's arrays.  AES dipole and
// quadrupole inputs are the traceless atomic negative-electron
// moments; the returned multipole potentials are derivatives with respect to
// those moments.

#include "gx.h"
#include "response.h"
static _Thread_local double *aes_cache;
static _Thread_local int loaded;
void gx_aescache(int n){
 free(aes_cache);aes_cache=n?malloc(4ull*n*n*sizeof(double)):NULL;loaded=0;
}

/* Global constants from axtb 2.0.1. */
static const double SQRTPI=1.772453850905516;
/* angstrom -> bohr (spec.md sec. 1.2) */
static const double AATOAA = 1.8897261246204404;

static inline double sqrt_cn(double cn)
{
    return sqrt(cn + 1e-12) - 1e-6;
}

static inline double first_order_g(double q)
{
    double a = q - SPLIT_OFFSET;
    double b = q + SPLIT_OFFSET;
    return 0.5 * (2.0 + SPLIT_SLOPE * (erf(a) + erf(b)));
}

static inline double first_order_g1(double q)
{
    double a = q - SPLIT_OFFSET;
    double b = q + SPLIT_OFFSET;
    return SPLIT_SLOPE * (exp(-a * a) + exp(-b * b)) / SQRTPI;
}

static inline double rep_kpen(int z)
{
    return z <= 2 ? REP_K2LIGHT : REP_K2;
}

static inline double pair_rvdw(const G *g, int i, int j)
{
    int za = g->z[i], zb = g->z[j];
    double s = elem[za].rvdw_scale + elem[zb].rvdw_scale;
    return 0.5 * s * vd(za, zb) * AATOAA;
}

/*
 * Isotropic electrostatics E1 + E2 + E3 + E4 plus the self-consistent
 * repulsion; returns the total energy and accumulates dE/dqs[t] into vs[t].
 */
double electro(const G *g, const double *qs, double *vs)
{
    if (!g || g->n <= 0 || g->s <= 0)
        return 0.0;

    const int nat = g->n;
    const int nsh = g->s;

    const size_t nat_sz = (size_t)nat;
    const size_t nsh_sz = (size_t)nsh;
    const size_t total = 6 * nat_sz + 9 * nsh_sz + 2 * nsh_sz * nsh_sz;
    double *buf = calloc(total, sizeof(double));
    if (!buf)
        return NAN;

    double *ptr = buf;
    double *qa    = ptr; ptr += nat_sz;
    double *fcn   = ptr; ptr += nat_sz;
    double *gval  = ptr; ptr += nat_sz;
    double *dgval = ptr; ptr += nat_sz;
    double *muq   = ptr; ptr += nat_sz;
    double *vrep  = ptr; ptr += nat_sz;

    double *mu    = ptr; ptr += nsh_sz;
    double *uval  = ptr; ptr += nsh_sz;
    double *refr  = ptr; ptr += nsh_sz;
    double *gam3  = ptr; ptr += nsh_sz;
    double *gam4  = ptr; ptr += nsh_sz;
    double *gq    = ptr; ptr += nsh_sz;
    double *gr    = ptr; ptr += nsh_sz;
    double *tq    = ptr; ptr += nsh_sz;
    double *w3    = ptr; ptr += nsh_sz;

    double *gamma = ptr; ptr += nsh_sz * nsh_sz;
    double *tau   = ptr;

    for (int t = 0; t < nsh; ++t)
        qa[g->atom[t]] += qs[t];

    for (int a = 0; a < nat; ++a) {
        fcn[a] = sqrt_cn(g->cn[a]);
        double q = qa[a];
        gval[a]  = first_order_g(q);
        dgval[a] = first_order_g1(q);
    }

    for (int t = 0; t < nsh; ++t) {
        int a = g->atom[t];
        int z = g->z[a];
        const El *e = &elem[z];
        const Sh *sh = &e->sh[g->loc[t]];

        mu[t]   = sh->ipea * (1.0 + e->ipea_cn * fcn[a]);
        uval[t] = sh->lgam * e->gam * (1.0 + e->gam_cn * fcn[a]);
        refr[t] = sh->refocc - sh->zeffsh;
        gam3[t] = e->gam3 * KSH3[sh->l];
        /* gam4 is the target parameter set's per-element fourth-order
         * coefficient; fall back to the 2.0.1 global value if zero. */
        gam4[t] = (e->gam4 != 0.0 ? e->gam4 : K4_FALLBACK) * KSH4[sh->l];
        muq[a] += mu[t] * qs[t];
    }

    /* Second- and third-order pair kernels. */
    for (int i = 0; i < nsh; ++i) {
        int ai = g->atom[i];
        for (int j = 0; j < nsh; ++j) {
            int aj = g->atom[j];
            int same = (ai == aj);
            double r = same ? 0.0 : dist(g->x, ai, aj);
            double eta = 2.0 / (1.0 / uval[i] + 1.0 / uval[j]);
            double ex = exp(-HUBBARD_EXP * r);
            size_t ij = (size_t)i * nsh_sz + (size_t)j;
            gamma[ij] = 1.0 / (r + ex / eta);
            if (same) {
                tau[ij] = -K3_ONSITE * eta * eta;
            } else {
                double x = r / eta;
                tau[ij] = K3_OFFSITE * x * (1.0 - 0.5 * K3_TEXP * x)
                          * exp(-K3_TEXP * x);
            }
        }
    }

    for (int i = 0; i < nsh; ++i) {
        int ai = g->atom[i];
        double sg = 0.0, sr = 0.0, st = 0.0;
        for (int j = 0; j < nsh; ++j) {
            size_t ij = (size_t)i * nsh_sz + (size_t)j;
            double gij = gamma[ij];
            sg += gij * qs[j];
            if (g->atom[j] != ai)
                sr += gij * refr[j];
            st += tau[ij] * qs[j];
        }
        gq[i] = sg;
        gr[i] = sr;
        tq[i] = st;
        w3[i] = qs[i] * qs[i] * gam3[i];
    }

    double energy = 0.0;
    for (int i = 0; i < nsh; ++i) {
        int ai = g->atom[i];
        double qi = qs[i];
        double q2 = qi * qi;
        energy += mu[i] * gval[ai] * qi;
        energy += 0.5 * qi * gq[i] + qi * gr[i];
        energy += q2 * gam3[i] * tq[i] / 3.0;
        energy += gam4[i] * q2 * q2 / 24.0;
    }

    /* Self-consistent repulsion (two-body). */
    for (int a = 0; a < nat; ++a) {
        int za = g->z[a];
        const El *ea = &elem[za];
        double ala = ea->arep * (1.0 + ea->rep_cn * fcn[a]);
        for (int b = a + 1; b < nat; ++b) {
            int zb = g->z[b];
            const El *eb = &elem[zb];
            double r = dist(g->x, a, b);
            if (!(r > 1e-12) || r > REP_CUTOFF)
                continue;

            double alb = eb->arep * (1.0 + eb->rep_cn * fcn[b]);
            double alpha = ala * alb / (ala + alb);
            double x = r + sqrt(ea->rep_roffset * eb->rep_roffset);
            double x_main = (REP_KEXP == 1.5) ? x * sqrt(x) : pow(x, REP_KEXP);
            double x_short = (REP_KEXP_SHORT == 2.0) ? x * x : pow(x, REP_KEXP_SHORT);
            double damp = exp(-alpha * x_main)
                        + REP_K_S * exp(-REP_ALPHA_SHORT * alpha * x_short);

            double k1 = 0.5 * (ea->rep_k1 + eb->rep_k1);
            double kp = 0.5 * (rep_kpen(za) + rep_kpen(zb));
            double rv = pair_rvdw(g, a, b);
            double t = rv / r;
            double t2 = t * t;
            double poly = 1.0 + k1 / r + kp * t2
                        + REP_K3 * t2 * t + REP_K4 * t2 * t2;
            double m = damp * poly;

            double zA = ea->zeff * (1.0 - ea->rep_q * qa[a]);
            double zB = eb->zeff * (1.0 - eb->rep_q * qa[b]);
            if(capture){
              double d=ea->zeff*eb->zeff*ea->rep_q*eb->rep_q*m;
              capture->atom[a*nat+b]+=d;capture->atom[b*nat+a]+=d;}
            energy += zA * zB * m;

            vrep[a] += -ea->zeff * ea->rep_q * zB * m;
            vrep[b] += -eb->zeff * eb->rep_q * zA * m;
        }
    }

    if(capture)for(int i=0;i<nsh;i++){
      int a=g->atom[i];double u=qa[a]-SPLIT_OFFSET,v=qa[a]+SPLIT_OFFSET;
      double g2=-2*SPLIT_SLOPE*(u*exp(-u*u)+v*exp(-v*v))/SQRTPI;
      for(int j=0;j<nsh;j++){
       double d=gamma[i*nsh+j]+2*tau[i*nsh+j]*(qs[i]*gam3[i]+qs[j]*gam3[j])/3;
       if(a==g->atom[j])d+=(mu[i]+mu[j])*dgval[a]+muq[a]*g2;
       if(i==j)d+=2*gam3[i]*tq[i]/3+.5*gam4[i]*qs[i]*qs[i];
       capture->es[i*nsh+j]=d;}}
    /* Accumulate shell potentials dE/dq_i. */
    for (int i = 0; i < nsh; ++i) {
        int ai = g->atom[i];
        double qi = qs[i];
        double vi = mu[i] * gval[ai] + muq[ai] * dgval[ai];
        vi += gq[i] + gr[i];

        double tw = 0.0;
        for (int j = 0; j < nsh; ++j)
            tw += w3[j] * tau[(size_t)i * nsh_sz + (size_t)j];
        vi += (2.0 * qi * gam3[i] * tq[i] + tw) / 3.0;
        vi += gam4[i] * qi * qi * qi / 6.0;
        vi += vrep[ai];

        vs[i] += vi;
    }

    free(buf);
    return energy;
}

/*
 * Anisotropic electrostatics (damped multipole interactions) with scaled
 * atomic dipoles and traceless quadrupoles.  Returns the energy and
 * accumulates dE/dqa, dE/dd (raw dipole) and dE/dQ (traceless quadrupole).
 */
double aes(const G *g, const double *qa, const double *d, const double *quad,
           double *va, double *vdip, double *vquad)
{
    if (!g || g->n <= 0)
        return 0.0;

    const int nat = g->n;
    const size_t nat_sz = (size_t)nat;
    double *buf = malloc(5 * nat_sz * sizeof(double));
    if (!buf)
        return NAN;

    double *fcn = buf;
    double *cscale = fcn + nat_sz;
    double *dsc = cscale + nat_sz;

    for (int a = 0; a < nat; ++a) {
        int z = g->z[a];
        fcn[a] = sqrt_cn(g->cn[a]);
        cscale[a] = 1.0 + elem[z].aes_dip_scale * fcn[a];
        for (int x = 0; x < 3; ++x)
            dsc[3 * a + x] = cscale[a] * d[3 * a + x];
    }

    const double w6[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
    double energy = 0.0;

    /* Pair loop with i as the higher index and j < i, r = x_j - x_i,
     * matching the reference potential sign bookkeeping. */
    for (int i = 1; i < nat; ++i) {
        const double *di = dsc + 3 * i;
        const double *qi = quad + 6 * i;
        double Qi[3][3] = {
            {qi[0], qi[1], qi[3]},
            {qi[1], qi[2], qi[4]},
            {qi[3], qi[4], qi[5]}
        };

        for (int j = 0; j < i; ++j) {
            double r[3] = {
                g->x[3 * j + 0] - g->x[3 * i + 0],
                g->x[3 * j + 1] - g->x[3 * i + 1],
                g->x[3 * j + 2] - g->x[3 * i + 2]
            };
            double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
            if (!(r2 > 0.0))
                continue;
            double rr_len = sqrt(r2);

            double rbar = pair_rvdw(g, i, j);
            double invr3 = 1.0 / (rr_len * r2);
            double invr5 = invr3 / r2;
            double invr7 = invr5 / r2;
            double invr9 = invr7 / r2;
            double invpow[4] = {invr3, invr5, invr7, invr9};
            double gk[4];
            if(aes_kernel)memcpy(gk,aes_kernel+4*(i*nat+j),sizeof(gk));
            else if(loaded)memcpy(gk,aes_cache+4*(i*nat+j),sizeof(gk));
            else for (int n = 0; n < 4; ++n) {
                double damp = 1.0 - erf(-AES_KEXP[n] * (rr_len - rbar));
                gk[n] = 0.5 * AES_KDMP[n] * damp * invpow[n];
            }
            if(aes_cache&&!loaded)memcpy(aes_cache+4*(i*nat+j),gk,sizeof(gk));
            if(capture)memcpy(capture->gk+4*(i*nat+j),gk,sizeof(gk));
            double g3 = gk[0], g5 = gk[1], g7 = gk[2], g9 = gk[3] / 3.0;

            const double *dj = dsc + 3 * j;
            const double *qj_raw = quad + 6 * j;
            double Qj[3][3] = {
                {qj_raw[0], qj_raw[1], qj_raw[3]},
                {qj_raw[1], qj_raw[2], qj_raw[4]},
                {qj_raw[3], qj_raw[4], qj_raw[5]}
            };

            double qir[3], qjr[3], Qidj[3], Qjdi[3];
            for (int x = 0; x < 3; ++x) {
                qir[x] = Qi[x][0] * r[0] + Qi[x][1] * r[1] + Qi[x][2] * r[2];
                qjr[x] = Qj[x][0] * r[0] + Qj[x][1] * r[1] + Qj[x][2] * r[2];
                Qidj[x] = Qi[x][0] * dj[0] + Qi[x][1] * dj[1] + Qi[x][2] * dj[2];
                Qjdi[x] = Qj[x][0] * di[0] + Qj[x][1] * di[1] + Qj[x][2] * di[2];
            }
            double rqir = r[0] * qir[0] + r[1] * qir[1] + r[2] * qir[2];
            double rqjr = r[0] * qjr[0] + r[1] * qjr[1] + r[2] * qjr[2];
            double dir = r[0] * di[0] + r[1] * di[1] + r[2] * di[2];
            double djr = r[0] * dj[0] + r[1] * dj[1] + r[2] * dj[2];
            double rQidj = r[0] * Qidj[0] + r[1] * Qidj[1] + r[2] * Qidj[2];
            double rQjdi = r[0] * Qjdi[0] + r[1] * Qjdi[1] + r[2] * Qjdi[2];

            double di_dj = di[0] * dj[0] + di[1] * dj[1] + di[2] * dj[2];
            double qir_qjr = qir[0] * qjr[0] + qir[1] * qjr[1] + qir[2] * qjr[2];
            double trQ = 0.0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    trQ += Qi[a][b] * Qj[a][b];

            double chi = qa[i], chj = qa[j];
            double e_qd = chj * dir - chi * djr;
            double e_qq = chj * rqir + chi * rqjr;
            double e_dd = di_dj * r2 - 3.0 * djr * dir;
            double e_dq = (5.0 * rqir * djr - 2.0 * rQidj * r2)
                        - (5.0 * dir * rqjr - 2.0 * rQjdi * r2);
            double e_q2 = 35.0 * rqir * rqjr - 20.0 * qir_qjr * r2
                        + 3.0 * trQ * r2 * r2;

            energy += e_qd * g3 + (e_qq + e_dd) * g5
                    - e_dq * g7 + e_q2 * g9;

            double rr6[6] = {
                r[0] * r[0],
                2.0 * r[0] * r[1],
                r[1] * r[1],
                2.0 * r[0] * r[2],
                2.0 * r[1] * r[2],
                r[2] * r[2]
            };
            double rdj[6] = {
                r[0] * dj[0],
                r[0] * dj[1] + r[1] * dj[0],
                r[1] * dj[1],
                r[0] * dj[2] + r[2] * dj[0],
                r[1] * dj[2] + r[2] * dj[1],
                r[2] * dj[2]
            };
            double rdi[6] = {
                r[0] * di[0],
                r[0] * di[1] + r[1] * di[0],
                r[1] * di[1],
                r[0] * di[2] + r[2] * di[0],
                r[1] * di[2] + r[2] * di[1],
                r[2] * di[2]
            };
            double rqj[6] = {
                r[0] * qjr[0],
                r[0] * qjr[1] + r[1] * qjr[0],
                r[1] * qjr[1],
                r[0] * qjr[2] + r[2] * qjr[0],
                r[1] * qjr[2] + r[2] * qjr[1],
                r[2] * qjr[2]
            };
            double rqi[6] = {
                r[0] * qir[0],
                r[0] * qir[1] + r[1] * qir[0],
                r[1] * qir[1],
                r[0] * qir[2] + r[2] * qir[0],
                r[1] * qir[2] + r[2] * qir[1],
                r[2] * qir[2]
            };

            va[j] += dir * g3 + rqir * g5;
            va[i] += -djr * g3 + rqjr * g5;

            double ci = cscale[i], cj = cscale[j];
            for (int x = 0; x < 3; ++x) {
                double vdi = chj * r[x] * g3
                           + (dj[x] * r2 - 3.0 * r[x] * djr) * g5
                           + (5.0 * r[x] * rqjr - 2.0 * r2 * qjr[x]) * g7;
                double vdj = -chi * r[x] * g3
                           + (di[x] * r2 - 3.0 * r[x] * dir) * g5
                           - (5.0 * rqir * r[x] - 2.0 * r2 * qir[x]) * g7;
                vdip[3 * i + x] += ci * vdi;
                vdip[3 * j + x] += cj * vdj;
            }

            for (int c = 0; c < 6; ++c) {
                double vqi = chj * rr6[c] * g5
                           - (5.0 * rr6[c] * djr - 2.0 * r2 * rdj[c]) * g7
                           + (35.0 * rr6[c] * rqjr
                              - 20.0 * r2 * rqj[c]
                              + 3.0 * r2 * r2 * w6[c] * qj_raw[c]) * g9;
                double vqj = chi * rr6[c] * g5
                           + (5.0 * rr6[c] * dir - 2.0 * r2 * rdi[c]) * g7
                           + (35.0 * rr6[c] * rqir
                              - 20.0 * r2 * rqi[c]
                              + 3.0 * r2 * r2 * w6[c] * qi[c]) * g9;
                vquad[6 * i + c] += vqi;
                vquad[6 * j + c] += vqj;
            }
        }
    }

    if(aes_cache)loaded=1;
    free(buf);
    return energy;
}
