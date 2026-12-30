#ifndef OBM_H
#define OBM_H
/* Thread-local. NULL path selects discovery. Nonzero status preserves prior values. */
int obm_param_load(const char *path);
int obm_param_text(const char *text);
void obm_param_reset(void);
const char *obm_param_error(void);
int obm_param_is_default(void);
/* ax, etemp, etemp_retry, one-center hardness, two-center hardness */
int obm_param_get(int z, double out[5]);
/* All arrays contiguous row-major, zero based. Distances in bohr.
 * Each contraction uses coefficients of normalized primitives.
 * dS[3,n,n] differentiates the center on the row, holding the column fixed.
 * For a nuclear coordinate assemble row minus column terms. */
int obm_overlap(int ns, const int *l, const int *off, const double *expn,
                 const double *coeff, const double *xyz, double *S, double *dS);
int obm_eri(int ns, const int *l, const int *off, const double *expn,
             const double *coeff, double *eri);
#include <stdint.h>
_Static_assert(sizeof(int) == 4, "requires 32-bit int ABI");
int obm_s(int na, const int32_t *Z, const double *r, int ns,
           const int32_t *atom, const int32_t *l, const int32_t *np,
           const int32_t *off, const double *e, const double *c, int n,
           double *S, double *d);
int obm_cart(int l, int n, const double *cart, double *sph);
int obm_low(int n, const double *S, const double *d, double *B, double *db);
/* offsets [na+1]. Optional principal mask [n] for projected complement. */
int obm_ortho(int n, int na, const int *off, const int *mask, const double *S,
               const double *d, double *B, double *db);
int obm_map(int n, const double *B, const double *dB, const double *S,
             const double *d, const double *C, double *X, double *dx);
int obm_pair(int n, int o, const double *X, int nt, const double *target,
              int k, int *ids, double *U);
int obm_gamma(int na, const double *r, const double *g, int coord, double *G,
               double *dG);
/* V concatenates hardness-scaled one-center blocks. H and dH pack
   h[6,6], (pq|rs)[6,6,6,6], scalar. U[n,6], X[n,n]. */
int obm_down(int n, int na, const int *off, const double *V, const double *G,
              const double *dG, const double *X, const double *dx,
              const double *U, const double *eps, const double *occ, int o,
              double ref, double ax, double *out, double *der, double *jout,
              double *kout);
int obm_contract(const double *d, const double *rdm, double *y);
int obm_spin(double *P);
int obm_roots(int nr, const double *P, const double *h, double *e, double *c);
int obm_ci(const double *P, const double *h, double *e, double *c);
int obm_dm(const double *l, const double *r, double *dm);
int obm_eval(int na, const int *Z, const double *r, const double *g, int ns,
              const int *atom, const int *l, const int *np, const int *off,
              const double *ex, const double *co, int n, double ref,
              const double *C, const double *eps, const double *occ,
              const double *V, int nt, const double *target, int k, double ax,
              int select, int coord, int *ids, double *U, double *h, double *dh,
              const double *P, double *E, double *c);
int obm_prepare(int n, const double *S, double *C);
int obm_cache(void **ctx);
void obm_free_cache(void *ctx);
int obm_fastci(void *ctx, const double *h, double *e, double *c, double *dm);
#include <stddef.h>
int obm_tdm1(const double *l, const double *r, double *out);
size_t obm_bytes(int n, int na, const int *f);
int obm_forward(void *ctx, void *work, int n, int na, const int *f,
                 const double *r, const double *g, const double *S,
                 const double *C, const double *eps, const double *occ, int o,
                 double ref, const double *V, int nt, const double *target,
                 int k, double ax, int select, int *ids, double *U, double *h,
                 double *E, double *ci, double *dm);
int obm_adjoint(void *work, int n, int na, const int *f, const double *r,
                 const double *C, const double *eps, int o, const double *V,
                 double ax, double *U, double *ci, double *dm, double *gs,
                 double *gc, double *ge, double *go, double *gr, double *gref,
                 double *tdm1);
int obm_trace(int na, const double *r, int ns, const int *atom, const int *l,
               const int *np, const int *off, const double *e, const double *c,
               int n, const double *gs, double *out);
void obm_sp(int na, int nb, const double *a, const double *b, const double *wa,
             const double *wb, int la, int lb, double pref, double rr,
             double *out);

/* Matrix-free singlet CI. Inputs are borrowed until the model is freed.
 * counts[6] must be zero-initialized. info[3] returns status, vector
 * length and singlet dimension. The plan must outlive its models. */
typedef struct obm_model obm_model;
typedef struct obm_plan obm_plan;
void *obm_mr_plan(int *counts);
void obm_mr_plan_free(obm_plan *plan);
void *obm_mr_fast(obm_plan *plan, int n, int core, int pairs, double *f,
                   double *B, double *W, double *X, double *G, double *U,
                   int na, int *off, int *info);
void *obm_mr_new(int n, int core, int rank, int pairs, double *f, double *B,
                  double *W, int *info);
void obm_mr_free(obm_model *model);
/* energies[2], roots[2,info[1]], stats[5]. Warm starts read both roots.
 * stats contains two residual norms, two spin diagnostics and iterations. */
int obm_mr_solve(obm_model *model, int cap, int steps, double tol,
                  double *energies, double *roots, double *stats, int warm);
int obm_mr_apply(obm_model *model, double *x, double *y, double *one,
                  double *two);
void obm_mr_project(obm_model *model, double *x, double *scratch);
void obm_mr_keys(obm_model *model, uint64_t *keys);
void obm_mr_occ(obm_plan *plan, uint64_t *occupations);
// Full normal-ordered MO mapping. Included after obm_reverse's helpers.
int obm_mr_map(int n, int na, int core, int t, const int *f, const double *r,
                const double *g, const double *S, const double *C,
                const double *eps, const double *occ, const double *V,
                double *ec, double *F0, double *P, double *R, double *dm,
                double *pair, double *gs, double *gc, double *ge, double *go,
                double *gr, double delta);
/* n=3*natoms. For seam steps grad[2,n], coupling[n]. Otherwise
 * grad[n] is the scalar objective gradient. B[n,n] stores inverse BFGS.
 * last[n] and step[n] persist between accepted steps. score[4] is output. */
int obm_step(int n, int seam, int hist, double gap, double limit,
              const double *grad, const double *coupling, double *B,
              double *last, double *step, double *score);
/* Second-order response, projected spin basis. Solve the orthogonal
 * complement of the two lowest roots for NRHS vectors [nrhs,dim].
 * Input rhs is -dH*c. The other root contribution is restored explicitly.
 * Return nonzero on loss of definiteness or failure to converge. */
int obm_mr_cp(obm_model *m,int root,const double *energy,const double *roots,
 int nrhs,const double *rhs,double *response,double *residual);
/* Normal-ordered one- and two-body energy multipliers [n,n] and
 * [n,n,n,n], in the uncompressed MO pair basis, for a single CSF root. */
int obm_mr_density(obm_model *m, const double *root, double *one, double *two);
#endif
