#include "libgxtb.h"
#include "mr_san.h"
#include "obm.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#define readarr(x, n) assert(fread(x, sizeof(*(x)), n, stdin) == (size_t)(n))
int main(void) {
  assert(!obm_param_load("params/obm1.toml") && obm_param_is_default() && gx_srobm());
  assert(!obm_param_load("tests/perturbed.toml") && !obm_param_is_default());
  assert(obm_param_text("[obm]\netemp = nan") && !obm_param_is_default());
  assert(!obm_param_text("[obm]\ntwo_body = 'full'\nci_solver = 'dense'"));
  assert(!gx_srobm() && gx_ci_solver() == 1);
  assert(obm_param_text("[obm]\nci_solver='auto'\nci_solver='davidson'"));
  assert(obm_param_text("[obm]\ntwo_body='unknown'"));
  assert(!gx_srobm() && gx_ci_solver() == 1);
  {
    double radius[] = {1., 2., 4.}, weight[3], chain[3];
    gx_sr_kernel(3, radius, weight, chain);
    for (int i = 0; i < 3; ++i)
      assert(chain[i] > 0 && chain[i] < weight[i] && weight[i] < 1);
  }
  obm_param_reset();
  assert(gx_srobm() && !gx_ci_solver());

  int a, n, o;
  readarr(&a, 1);
  readarr(&n, 1);
  readarr(&o, 1);
  int z[a], f[a + 1], ids[6], l = n * n;
  double x[3 * a], g[a], E, C[l], S[l], D[3 * l], Q[6 * l], H[l], q[a], cn[a],
      e[n], occ[n], grad[3 * a], stat[4];
  readarr(z, a);
  readarr(f, a + 1);
  readarr(x, 3 * a);
  readarr(g, a);
  int nv = 0;
  for (int i = 0; i < a; i++) {
    int u = f[i + 1] - f[i];
    nv += u * u * u * u;
  }
  double V[nv];
  readarr(V, nv);
  double U[6 * n], h[1333], roots[2], ci[800], dm[3999], bs[3 * l], bc[3 * l],
      be[3 * n], bo[3 * n], br[9 * a], w[3], td[36], gamma[l];
  void *ctx = NULL, *work = malloc(obm_bytes(n, a, f));
  assert(work && !obm_cache(&ctx));
  for (int it = 0; it < 2; it++) {
    assert(!gx_run(a, z, x, 0, 4000, 0, NULL, NULL, NULL, NULL, NULL, NULL, q,
                   cn, S, D, Q, H, &E, C, e, occ, NULL, grad));
    {
      double density[l], tangent[3 * a], jet[4 * (2 * l + 1)];
      for (int i = 0; i < 3 * a; i++)
        tangent[i] = (i == it);
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
          double value = 0;
          for (int k = 0; k < n; k++)
            value += C[i * n + k] * occ[k] * C[j * n + k];
          density[i * n + j] = value;
        }
      double *K = calloc((size_t)n * (n + 1) / 2 * l, sizeof(double));
      assert(K && !gx_mixed(a, z, n, x, density, tangent, tangent, NULL, NULL,
                            jet, K));
      for (int i = 0; i < l; i++)
        assert(fabs(jet[i] - S[i]) < 1e-12);
      free(K);
    }
    assert(!obm_forward(ctx, work, n, a, f, x, g, S, C, e, occ, o, E, V, 0,
                         NULL, 0, .55, 1, ids, U, h, roots, ci, dm));
    assert(!obm_adjoint(work, n, a, f, x, C, e, o, V, .55, U, ci, dm, bs, bc,
                         be, bo, br, w, td));
    for (int i = 0; i < l; i++) {
      gamma[i] = 0;
      for (int j = 0; j < 36; j++)
        gamma[i] += U[6 * (i / n) + j / 6] * td[j] * U[6 * (i % n) + j % 6];
    }
    exercise(n, a, o, f, x, g, S, C, e, occ, V, E, bs, bc, be, bo, br, gamma,
             roots);
    double out[15 * a], stats[16];
    assert(!gx_response(a, z, x, 0, 4000, S, D, Q, H, q, cn, C, e, occ, w, bs,
                        bc, be, bo, gamma, NULL, br, roots[1] - roots[0], out,
                        stats));
    for (int j = 0; j < 4; j++) {
      int k = j % 3;
      double etf[3 * a], gaps[2];
      int flag;
      assert(!gx_window(n, o, 6, e, NULL, ids, 1e-5, gaps, &flag));
      if (j == 3)
        gx_etf_output(etf);
      assert(!gx_pullback(a, z, x, 0, 4000, S, D, Q, H, q, cn, C, e, occ, w[k],
                          bs + k * l, bc + k * l, be + k * n, bo + k * n,
                          j == 3 ? gamma : NULL, grad, stat));
      assert(isfinite(grad[0]));
      printf("%d %d %.12g %.12g\n", a, j, grad[0], stat[1]);
    }
  }
  free(work);
  obm_free_cache(ctx);
  return 0;
}
