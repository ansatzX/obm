// SPDX-License-Identifier: LGPL-3.0-or-later
#ifndef LIBGXTB_H
#define LIBGXTB_H
#include <stdint.h>
int gx_pairing(void);
int gx_ci_solver(void);
int gx_srobm(void);
void gx_sr_kernel(int n, const double *r, double *weight, double *chain);
double gx_sr_omega(void);
// dims = [nsh,nao,nprim_tot]. Integers and offsets zero-based.
int gx_size(int32_t n, const int32_t *z, int32_t *dims);
// Bohr, Hartree, K. Closed shell. All outputs optional, row-major.
// C[mu,i], D[3,nao,nao], Q[6,nao,nao] traceless. Set basis_only for atoms.
// Return 0 success, 1 nonconvergence, negative invalid input or computation
// error.
int gx_run(int32_t n, const int32_t *z, const double *x, double charge,
           double temp, int32_t basis_only, int32_t *shell_atom,
           int32_t *shell_l, int32_t *shell_nprim, int32_t *shell_prim_offset,
           double *prim_exp, double *prim_coeff, double *q, double *cn,
           double *S, double *D, double *Q, double *H, double *energy,
           double *C, double *eps, double *occ, double *terms, double *grad);
int gx_pullback(int32_t n, const int32_t *z, const double *x, double charge,
                double temp, const double *S, const double *D, const double *Q,
                const double *H, const double *q, const double *cn,
                const double *C, const double *e, const double *occ, double w,
                const double *bS, const double *bC, const double *be,
                const double *bn, const double *gamma, double *grad,
                double *stats);
void gx_tight(int flag);
int gx_pullback_block(int32_t n, const int32_t *z, const double *x,
                      double charge, double temp, const double *S,
                      const double *D, const double *Q, const double *H,
                      const double *q, const double *cn, const double *C,
                      const double *e, const double *occ, double w,
                      const double *bS, const double *bC, const double *be,
                      const double *bn, const double *gamma,
                      const double *blocks, double *grad, double *stats);

int gx_window(int, int, int, const double *, const double *, int *, double,
              double *, int *);
int gx_element(int, int *, double *, double *, double *, double *);
void gx_solver_mode(int);
double gx_fermi_div(double, double, double, double);
int gx_chi_sqrt(int, const double *, double, double, double *, double *);
void gx_etf_output(double *);
int gx_response(int n, const int *z, const double *x, double charge,
                double temp, const double *S, const double *D, const double *Q,
                const double *H, const double *q, const double *cn,
                const double *C, const double *e, const double *occ,
                const double *w, const double *bS, const double *bC,
                const double *be, const double *bn, const double *gamma,
                const double *blocks, const double *direct, double gap,
                double *out, double *stats);
int gx_theta(int, double, const double *, const double *, const double *,
             const double *, double *, double *);
/* Optional diagnostic buffer [4,m,m] for gx_response. Reset after use. */
void gx_solution(double *);
void gx_block_mode(int);
void gx_translation(double *);
/* Thread-local borrowed density [n,n]. Clear with gx_guess(0,NULL).
 * Geometry mode solves only the two energy and one coupling columns.
 * Set mode=0 before requesting physical NACs. */
void gx_guess(int n, const double *density);
void gx_geometry_mode(int mode);
/* Closed-shell fixed-density mixed derivatives. x, xa, xb [nat,3],
 * density and its two tangents [m,m]. Output [4, 2*m*m+1] holds
 * value, a, b, ab of S, F and energy (without entropy). Nullable
 * tangent pointers denote zero. Optional kernel [m*(m+1)/2,m,m]
 * maps a symmetric lower triangle (row order) to dF. */
int gx_mixed(int nat,const int *z,int m,const double *x,const double *p,
 const double *xa,const double *xb,const double *pa,const double *pb,
 double *out,double *kernel);
int gx_is_tight(void);
#endif
