#include "gx.h"
#include "libgxtb.h"
int gx_element(int z, int *l, double *e, double *c, double *gam, double *occ) {
  if (z < 1 || z > 103)
    return -1;
  const El *a = elem + z;
  *gam = a->gam;
  for (int i = 0; i < a->ns; i++) {
    const Sh *t = a->sh + i;
    l[2 * i] = t->l;
    l[2 * i + 1] = t->ng;
    occ[i] = t->refocc;
    for (int j = 0; j < t->ng; j++) {
      e[9 * i + j] = t->exp[j];
      c[9 * i + j] = t->co[j];
    }
  }
  return a->ns;
}
/* Maximize Tr(Pold Pselected) among k-column subspaces.
   cross is previous active orbitals transposed times mixed metric times new
   MOs. */
int gx_window(int m, int o, int k, const double *e, const double *cross,
              int *ids, double threshold, double *gaps, int *flag) {
  if (k <= 0 || k > m || o < 0 || o > m || !e || !ids || !gaps || !flag ||
      !(threshold >= 0))
    return -1;
  int *used = calloc(m, sizeof(int));
  if (!used)
    return -2;
  *flag = 0;
  gaps[0] = gaps[1] = INFINITY;
  for (int a = 0; a < k; a++) {
    if (cross) {
      double best = -1;
      for (int j = 0; j < m; j++)
        if (!used[j]) {
          double score = 0;
          for (int i = 0; i < k; i++)
            score += cross[i * m + j] * cross[i * m + j];
          if (score > best) {
            best = score;
            ids[a] = j;
          }
        }
      if (!(best > 0)) {
        free(used);
        return 2;
      }
    }
    if (ids[a] < 0 || ids[a] >= m || used[ids[a]]) {
      free(used);
      return 1;
    }
    used[ids[a]] = 1;
  }
  for (int j = 0; j < m; j++)
    if (!used[j])
      for (int a = 0; a < k; a++) {
        int t = j >= o;
        gaps[t] = fmin(gaps[t], fabs(e[j] - e[ids[a]]));
      }
  *flag = fmin(gaps[0], gaps[1]) <= threshold;
  free(used);
  return 0;
}
