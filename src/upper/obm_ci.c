#include "obm.h"
#include <cblas.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
extern void dsyev_(char *, char *, int *, double *, int *, double *, double *,
                   int *, int *);
static int pop(int i) {
  int k = 0;
  while (i) {
    k++;
    i &= i - 1;
  }
  return k;
}
static int flip(int *x, int i) {
  int b = 1 << i, s = pop(*x & (b - 1));
  *x ^= b;
  return s % 2 ? -1 : 1;
}
static void index6(int *str, int *id) {
  int k = 0;
  for (int i = 0; i < 64; i++)
    if (pop(i) == 3) {
      str[k] = i;
      id[i] = k++;
    }
}
static int solve(int n, double *M, double *e) {
  int l = 68 * n, rc;
  double w[l];
  dsyev_("V", "U", &n, M, &n, e, w, &l, &rc);
  return rc;
}
/* S- S+ on the Ms=0 determinant basis. Cache the nullspace by caller. */
int obm_spin(double *P) {
  int str[20], id[64];
  index6(str, id);
  double *H = calloc(400 * 400, sizeof(double)), e[400];
  if (!H)
    return -2;
  for (int t = 0; t < 400; t++) {
    int x = str[t / 20] + 64 * str[t % 20];
    for (int i = 0; i < 6; i++)
      if ((x >> (6 + i) & 1) && !(x >> i & 1)) {
        int y = x, s = flip(&y, 6 + i);
        s *= flip(&y, i);
        for (int j = 0; j < 6; j++)
          if ((y >> j & 1) && !(y >> (j + 6) & 1)) {
            int z = y, b = flip(&z, j);
            b *= flip(&z, j + 6);
            H[400 * t + 20 * id[z & 63] + id[z >> 6]] += s * b;
          }
      }
  }
  int rc = solve(400, H, e);
  if (!rc && (fabs(e[174]) > 1e-9 || e[175] < 1))
    rc = -3;
  if (!rc)
    memcpy(P, H, 175 * 400 * sizeof(double));
  free(H);
  return rc;
}
/* One-time spin and connectivity cache. No geometry-dependent values. */
typedef struct {
  double P[175][400];
  int col[400][5], nc[400], idx[1332];
  double *dense;
  int row[15401];
  unsigned short *j;
  double *val;
} cache;
static int tri(int a, int b) {
  return a >= b ? a * (a + 1) / 2 + b : b * (b + 1) / 2 + a;
}
static void emit(cache *L, int t, int u, int j, double factor) {
  for (int a = 0; a < L->nc[t]; a++)
    for (int b = 0; b < L->nc[u]; b++) {
      int i = L->col[t][a], k = L->col[u][b];
      if (i >= k)
        L->dense[252 * tri(i, k) + L->idx[j]] +=
            factor * L->P[i][t] * L->P[k][u];
    }
}
void obm_free_cache(void *ctx) {
  cache *L = ctx;
  if (L) {
    free(L->dense);
    free(L->val);
    free(L->j);
    free(L);
  }
}
static void build(const double *h, double *H, const double *l, const double *r,
                  double *dm, cache *L) {
  int str[20], id[64];
  index6(str, id);
  for (int t = 0; t < 400; t++) {
    int x = str[t / 20] + 64 * str[t % 20];
    for (int q = 0; q < 12; q++)
      if (x >> q & 1) {
        int y = x, b = flip(&y, q);
        for (int p = q / 6 * 6; p < q / 6 * 6 + 6; p++)
          if (!(y >> p & 1)) {
            int z = y, c = b * flip(&z, p), u = 20 * id[z & 63] + id[z >> 6],
                j = p % 6 * 6 + q % 6;
            if (L)
              emit(L, t, u, j, c);
            else if (H)
              H[400 * t + u] += c * h[j];
            else
              dm[j] += c * l[u] * r[t];
          }
        for (int s = 0; s < 12; s++)
          if (y >> s & 1) {
            int z = y, c = b * flip(&z, s);
            for (int a = s / 6 * 6; a < s / 6 * 6 + 6; a++)
              if (!(z >> a & 1)) {
                int w = z, d = c * flip(&w, a);
                for (int p = q / 6 * 6; p < q / 6 * 6 + 6; p++)
                  if (!(w >> p & 1)) {
                    int v = w, f = d * flip(&v, p),
                        u = 20 * id[v & 63] + id[v >> 6],
                        j = 36 + ((p % 6 * 6 + q % 6) * 6 + a % 6) * 6 + s % 6;
                    if (L)
                      emit(L, t, u, j, .5 * f);
                    else if (H)
                      H[400 * t + u] += .5 * f * h[j];
                    else
                      dm[j] += f * l[u] * r[t];
                  }
              }
          }
      }
  }
}
int obm_roots(int nr, const double *P, const double *h, double *e, double *c) {
  if (nr < 1 || nr > 175)
    return -1;
  double *H = calloc(400 * 400 + 175 * 400 + 175 * 175, sizeof(double));
  if (!H)
    return -2;
  double *A = H + 400 * 400, *B = A + 175 * 400, d[175];
  build(h, H, NULL, NULL, NULL, NULL);
  cblas_dgemm(101, 111, 111, 175, 400, 400, 1, P, 400, H, 400, 0, A, 400);
  cblas_dgemm(101, 111, 112, 175, 175, 400, 1, A, 400, P, 400, 0, B, 175);
  int rc = solve(175, B, d);
  if (!rc) {
    cblas_dgemm(101, 111, 111, nr, 400, 175, 1, B, 175, P, 400, 0, c, 400);
    for (int i = 0; i < nr; i++)
      e[i] = d[i] + h[1332];
  }
  free(H);
  return rc;
}
int obm_dm(const double *l, const double *r, double *dm) {
  memset(dm, 0, 1333 * sizeof(double));
  build(NULL, NULL, l, r, dm, NULL);
  for (int i = 0; i < 400; i++)
    dm[1332] += l[i] * r[i];
  return 0;
}
int obm_ci(const double *P, const double *h, double *e, double *c) {
  return obm_roots(2, P, h, e, c);
}
int obm_cache(void **ctx) {
  cache *L = calloc(1, sizeof(cache));
  if (!L)
    return -1;
  int str[20], id[64], k = 0, visited[400] = {0};
  index6(str, id);
  for (int i = 0; i < 36; i++)
    L->idx[i] = tri(i / 6, i % 6);
  for (int i = 0; i < 1296; i++)
    L->idx[36 + i] = 21 + tri(L->idx[i / 36], L->idx[i % 36]);
  for (int t = 0; t < 400; t++)
    if (!visited[t]) {
      int group[20], m = 0;
      for (int j = t; j < 400; j++)
        if ((str[j / 20] ^ str[j % 20]) == (str[t / 20] ^ str[t % 20]) &&
            (str[j / 20] & str[j % 20]) == (str[t / 20] & str[t % 20])) {
          visited[j] = 1;
          group[m++] = j;
        }
      double H[400] = {0}, d[20];
      for (int a = 0; a < m; a++) {
        int x = str[group[a] / 20] + 64 * str[group[a] % 20];
        for (int i = 0; i < 6; i++)
          if ((x >> (6 + i) & 1) && !(x >> i & 1)) {
            int y = x, s = flip(&y, 6 + i);
            s *= flip(&y, i);
            for (int j = 0; j < 6; j++)
              if ((y >> j & 1) && !(y >> (j + 6) & 1)) {
                int z = y, b = flip(&z, j);
                b *= flip(&z, j + 6);
                for (int u = 0; u < m; u++)
                  if (group[u] == 20 * id[z & 63] + id[z >> 6])
                    H[m * a + u] += s * b;
              }
          }
      }
      if (solve(m, H, d))
        goto bad;
      for (int i = 0; i < m && fabs(d[i]) < 1e-9; i++) {
        if (k >= 175)
          goto bad;
        for (int j = 0; j < m; j++) {
          int a = group[j];
          if (L->nc[a] >= 5)
            goto bad;
          L->col[a][L->nc[a]++] = k;
          L->P[k][a] = H[i * m + j];
        }
        k++;
      }
    }
  if (k != 175)
    goto bad;
  L->dense = calloc(15400 * 252, sizeof(double));
  if (!L->dense)
    goto bad;
  build(NULL, NULL, NULL, NULL, NULL, L);
  int nz = 0;
  for (int i = 0; i < 15400 * 252; i++)
    if (fabs(L->dense[i]) > 1e-14)
      nz++;
  L->val = malloc(nz * sizeof(double));
  L->j = malloc(nz * sizeof(unsigned short));
  if (!L->val || !L->j)
    goto bad;
  nz = 0;
  for (int i = 0; i < 15400; i++) {
    L->row[i] = nz;
    for (int j = 0; j < 252; j++) {
      double x = L->dense[i * 252 + j];
      if (fabs(x) > 1e-14) {
        L->val[nz] = x;
        L->j[nz++] = j;
      }
    }
  }
  L->row[15400] = nz;
  free(L->dense);
  L->dense = NULL;
  *ctx = L;
  return 0;
bad:
  obm_free_cache(L);
  return -2;
}
extern void dsyevr_(char *, char *, char *, int *, double *, int *, double *,
                    double *, int *, int *, double *, int *, double *, double *,
                    int *, int *, double *, int *, int *, int *, int *);
int obm_fastci(void *ctx, const double *h, double *e, double *c, double *dm) {
  cache *L = ctx;
  double H[175 * 175], x[252] = {0}, d[175], z[350], work[13000], ab = 0;
  int cnt[252] = {0}, is[350], iw[1800], lw = 13000, li = 1800, m, n = 175,
      il = 1, iu = 2, rc;
  for (int i = 0; i < 1332; i++) {
    x[L->idx[i]] += h[i];
    cnt[L->idx[i]]++;
  }
  for (int i = 0; i < 252; i++)
    x[i] /= cnt[i];
  for (int i = 0, t = 0; i < n; i++)
    for (int j = 0; j <= i; j++, t++) {
      double s = 0;
      for (int b = L->row[t]; b < L->row[t + 1]; b++)
        s += L->val[b] * x[L->j[b]];
      H[n * i + j] = s;
    }
  dsyevr_("V", "I", "U", &n, H, &n, &ab, &ab, &il, &iu, &ab, &m, d, z, &n, is,
          work, &lw, iw, &li, &rc);
  if (rc || m != 2)
    return -1;
  for (int i = 0; i < 2; i++)
    e[i] = h[1332] + d[i];
  cblas_dgemm(101, 111, 111, 2, 400, n, 1, z, n, *L->P, 400, 0, c, 400);
  double grad[3][252] = {0};
  for (int i = 0, t = 0; i < n; i++)
    for (int j = 0; j <= i; j++, t++) {
      double f = i == j ? 1 : 2, aa = f * z[i] * z[j],
             bb = f * z[n + i] * z[n + j],
             ab = .5 * f * (z[i] * z[n + j] + z[j] * z[n + i]);
      for (int b = L->row[t]; b < L->row[t + 1]; b++) {
        int k = L->j[b];
        double v = L->val[b];
        grad[0][k] += v * aa;
        grad[1][k] += v * bb;
        grad[2][k] += v * ab;
      }
    }
  for (int a = 0; a < 3; a++) {
    for (int i = 0; i < 1332; i++)
      dm[1333 * a + i] = (i < 36 ? 1 : 2) * grad[a][L->idx[i]] / cnt[L->idx[i]];
    dm[1333 * a + 1332] = a < 2;
  }
  return 0;
}
int obm_tdm1(const double *l, const double *r, double *out) {
  int str[20], id[64];
  index6(str, id);
  memset(out, 0, 36 * sizeof(double));
  for (int t = 0; t < 400; t++) {
    int x = str[t / 20] + 64 * str[t % 20];
    for (int q = 0; q < 12; q++)
      if (x >> q & 1) {
        int y = x, s = flip(&y, q);
        for (int p = q / 6 * 6; p < q / 6 * 6 + 6; p++)
          if (!(y >> p & 1)) {
            int z = y, b = flip(&z, p);
            out[p % 6 * 6 + q % 6] +=
                s * b * l[20 * id[z & 63] + id[z >> 6]] * r[t];
          }
      }
  }
  return 0;
}
