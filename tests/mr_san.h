#include "mr.c"
#include <assert.h>
int obm_mr_map(int, int, int, int, const int *, const double *, const double *,
                const double *, const double *, const double *, const double *,
                const double *, double *, double *, double *, double *,
                double *, double *, double *, double *, double *, double *,
                double *, double);
static void exercise(int n, int a, int o, int *f, double *x, double *g,
                     double *S, double *C, double *e, double *occ, double *V,
                     double E, double *gs, double *gc, double *ge, double *go,
                     double *gr, double *gamma, double *roots_out) {
  int m = n * n, t = 0, info[3] = {0};
  for (int i = 0; i < a; i++)
    t += (f[i + 1] - f[i]) * (f[i + 1] - f[i]);
  double *XG = calloc(2 * m, sizeof(double)),
         *F = calloc(m * (2 + 4 * t), sizeof(double)), *B = F + m,
         *R = B + m * t, *dm = R + m * t, *pair = dm + m;
  assert(F);
  assert(!obm_mr_map(n, a, o - 3, t, f, x, g, S, C, e, occ, V, &E, F, B, R,
                      NULL, XG, NULL, NULL, NULL, NULL, NULL, 0));
  int counts[6] = {0};
  Plan *plan = obm_mr_plan(counts);
  assert(plan);
  Model *ci =
      obm_mr_fast(plan, n, o - 3, t, F, B, R, XG, XG + m, V, a, f, info);
  assert(ci);
  double *roots = calloc(2 * ci->nd, sizeof(double)), stat[5], ev[2];
  assert(roots);
  assert(!obm_mr_solve(ci, 64, 200, 1e-11, ev, roots, stat, 0));
  {
    double *two = calloc((size_t)m * m, sizeof(double));
    double *buf = calloc(2 * ci->nd, sizeof(double));
    assert(two && buf);
    Model *dense = obm_mr_fast(plan, n, o - 3, t, F, B, R, NULL, NULL, NULL, 0,
                               NULL, info);
    assert(dense && dense->nd == ci->nd);
    assert(!obm_mr_density(dense, roots, dm, two));
    assert(!obm_mr_apply(dense, roots, buf, NULL, NULL));
    for (int i = 0; i < ci->nd; i++)
      assert(fabs(buf[i] - ev[0] * roots[i]) < 1e-9);
    memset(buf, 0, ci->nd * sizeof(double));
    buf[0] = 1e-4;
    for (int k = 0; k < 2; k++) {
      double res;
      assert(!obm_mr_cp(ci, k, ev, roots, 1, buf, buf + ci->nd, &res));
      assert(res < 1e-12);
    }
    obm_mr_free(dense);
    free(two);
    free(buf);
  }
  for (int k = 0; k < 3; k++) {
    memset(dm, 0, sizeof(double) * m * (1 + 2 * t));
    assert(!obm_mr_apply(ci, roots + (k > 0) * ci->nd,
                          roots + (k == 1) * ci->nd, dm, pair));
    assert(!obm_mr_map(n, a, o - 3, t, f, x, g, S, C, e, occ, V, &E, F, B, R,
                        dm, pair, gs + k * m, gc + k * m, ge + k * n,
                        go + k * n, gr + k * 3 * a, k < 2));
  }
  roots_out[0] = ev[0];
  roots_out[1] = ev[1];
  memcpy(gamma, dm, m * sizeof(double));
  printf("FOCI %d %d %.14g %.14g\n", n, ci->ncs, ev[0] + E, ev[1] + E);
  free(roots);
  obm_mr_free(ci);
  free(F);
  free(XG);
  obm_mr_plan_free(plan);
}
