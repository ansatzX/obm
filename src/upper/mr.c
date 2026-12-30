// SPDX-License-Identifier: LGPL-3.0-or-later
#include "blas.h"
#include "obm.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef uint64_t Key;
typedef struct {
  Key row, col;
  int idx;
} Link;
typedef struct {
  int k, h, v, s, q, cap, len, nr, nc;
  Link *l;
  Key *r, *c;
  int *ix;
} Group;
typedef struct obm_model {
  void *fast;
  int m, n, c, v, rank, ng, nd, cap, ncs;
  Key *det;
  Group g[512];
  int *flip, *off;
  double *diag, *f, *B, *W;
  double *pair_density;
  int precise_ritz;
} Model;
static int bits(int x) {
  int k = 0;
  while (x) {
    k++;
    x &= x - 1;
  }
  return k;
}
static int cmp(const void *a, const void *b) {
  Key x = *(const Key *)a, y = *(const Key *)b;
  return (x > y) - (x < y);
}
static int find(const Key *a, int n, Key z) {
  int l = 0, r = n;
  while (l < r) {
    int m = (l + r) / 2;
    if (a[m] < z)
      l = m + 1;
    else
      r = m;
  }
  return l;
}
static Key ext(int n, int k, int i, int off) {
  if (!k)
    return 0;
  if (k == 1)
    return i + off;
  (void)n;
  int t = 1;
  while (i >= t)
    i -= t++;
  return (i + off) + ((Key)(t + off) << 10);
}
static int choose(int n, int k) {
  return k == 2 ? n * (n - 1) / 2 : k == 1 ? n : 1;
}
/* Quasiparticles are ordered active, hole, virtual. Their spin label is
   physical spin (opposite to the missing core electron). */
static int basis_ci(Model *M) {
  int c = M->c, v = M->v;
  for (int h = 0; h <= M->rank; h++)
    for (int p = 0; p <= M->rank; p++) {
      for (int a = 0; a < 4096; a++) {
        if (bits(a) != 6 + h - p)
          continue;
        int sa = bits(a & 0x555);
        for (int i = 0; i < choose(2 * c, h); i++) {
          Key u = ext(2 * c, h, i, 1);
          int b = sa + (h > 0 && (u & 1)) + (h > 1 && ((u >> 10) & 1));
          for (int j = 0; j < choose(2 * v, p); j++) {
            Key w = ext(2 * v, p, j, 1);
            int s = b + (p > 0 && (w & 1)) + (p > 1 && ((w >> 10) & 1));
            if (s == 4 + h)
              M->ncs--;
            if (s != 3 + h)
              continue;
            M->ncs++;
            if (M->nd == M->cap) {
              M->cap = M->cap ? 2 * M->cap : 1024;
              Key *q = realloc(M->det, sizeof(Key) * M->cap);
              if (!q)
                return 1;
              M->det = q;
            }
            M->det[M->nd++] = a | (u << 12) | (w << 32);
          }
        }
      }
    }
  qsort(M->det, M->nd, sizeof(Key), cmp);
  return 0;
}
static int decode(Model *M, Key z, int *a) {
  int n = 0;
  for (int i = 0; i < 12; i++)
    if ((z >> i) & 1)
      a[n++] = i;
  for (int i = 0; i < 4; i++) {
    int x = (z >> (12 + 10 * i)) & 1023;
    if (x)
      a[n++] = 11 + x + (i >= 2 ? 2 * M->c : 0);
  }
  return n;
}
static int hole(Model *M, int x) { return x >= 12 && x < 12 + 2 * M->c; }
static int physical(Model *M, int x) {
  return x < 12 ? x + 2 * M->c : hole(M, x) ? ((x - 12) ^ 1) : x;
}
static int links(Model *M) {
  int nd = M->nd;
  M->off = calloc(nd + 1, sizeof(int));
  M->flip = calloc((size_t)nd * 26, sizeof(int));
  M->diag = calloc(nd, sizeof(double));
  if (!M->off || !M->flip || !M->diag)
    return 1;
  int tab[5][3][3][9][3] = {0};
  for (int i = 0; i < nd; i++) {
    int a[12], k = decode(M, M->det[i], a), nh = 0, np = 0;
    for (int j = 0; j < k; j++) {
      int x = a[j], u = physical(M, x) / 2;
      nh += hole(M, x);
      np += x >= 12 + 2 * M->c;
      M->diag[i] += (hole(M, x) ? -1 : 1) * M->f[u * M->n + u];
    }
    int flip[12], ns = 0;
    for (int j = 0; j < k; j++) {
      if (j + 1 < k && a[j] / 2 == a[j + 1] / 2) {
        j++;
        continue;
      }
      flip[ns++] = j;
    }
    int t = M->off[i];
    for (int j = 0; j < ns; j++)
      for (int l = 0; l < j; l++) {
        int b = flip[j], d = flip[l];
        if (!((a[b] ^ a[d]) & 1))
          continue;
        Key z = M->det[i];
        for (int r = 0; r < 2; r++) {
          int pos = r ? b : d, x = a[pos];
          if (x < 12)
            z ^= (Key)3 << (x & ~1);
          else {
            int field = 12 + 10 * (pos - (k - nh - np)) +
                        (hole(M, x) ? 0 : 2 - nh) * 10;
            z += (x & 1) ? -((Key)1 << field) : ((Key)1 << field);
          }
        }
        int u = find(M->det, nd, z);
        if (u == nd || M->det[u] != z)
          return 2;
        M->flip[t++] = u;
      }
    M->off[i + 1] = t;
    for (int mask = 0; mask < (1 << k); mask++) {
      int r = bits(mask);
      if (r > 4)
        continue;
      int h = 0, p = 0, sp = 0, neg = 0, ir = 0, ih = 0, ip = 0;
      Key row = 0, col = 0;
      for (int j = 0; j < k; j++) {
        int x = a[j];
        if ((mask >> j) & 1) {
          h += hole(M, x);
          p += x >= 12 + 2 * M->c;
          sp += (x & 1) ? -1 : 1;
          neg += j - ir + (hole(M, x) && !(x & 1));
          row |= (Key)(x + 1) << (10 * ir++);
        } else if (x < 12)
          col |= (Key)1 << x;
        else if (hole(M, x))
          col |= (Key)(x - 11) << (12 + 10 * ih++);
        else
          col |= (Key)(x - 11 - 2 * M->c) << (32 + 10 * ip++);
      }
      if (r - h > 2 || h > 2 || abs(sp) > 4 - r)
        continue;
      int *id = &tab[r][nh - h][np - p][sp + 4][h];
      if (!*id)
        *id = ++M->ng;
      if (M->ng > 512)
        return 1;
      Group *g = M->g + *id - 1;
      g->k = r;
      g->h = nh - h;
      g->v = np - p;
      g->s = sp;
      g->q = r - 2 * h;
      if (g->len == g->cap) {
        int cap = g->cap ? g->cap * 2 : 256;
        Link *q = realloc(g->l, sizeof(Link) * cap);
        if (!q)
          return 1;
        g->l = q;
        g->cap = cap;
      }
      g->l[g->len++] = (Link){row, col, neg % 2 ? -i - 1 : i + 1};
    }
  }
  return 0;
}
static int unique(Key *a, int n) {
  qsort(a, n, sizeof(Key), cmp);
  int k = 0;
  for (int i = 0; i < n; i++)
    if (!k || a[i] != a[k - 1])
      a[k++] = a[i];
  return k;
}
static int match(Group *a, Group *b) {
  int k = a->k + b->k;
  return (k == 2 || k == 4) && a->h == b->h && a->v == b->v && a->s == b->s &&
         a->q == b->q;
}
static int prepare(Model *M) {
  for (int i = 0; i < M->ng; i++) {
    Group *g = M->g + i;
    g->c = malloc(sizeof(Key) * g->len);
    g->r = malloc(sizeof(Key) * g->len);
    if (!g->c || !g->r)
      return 1;
    for (int j = 0; j < g->len; j++) {
      g->c[j] = g->l[j].col;
      g->r[j] = g->l[j].row;
    }
    g->nr = unique(g->r, g->len);
    g->nc = unique(g->c, g->len);
    g->ix = calloc((size_t)g->nr * g->nc, sizeof(int));
    if (!g->ix)
      return 1;
    for (int j = 0; j < g->len; j++) {
      Link e = g->l[j];
      int r = find(g->r, g->nr, e.row), c = find(g->c, g->nc, e.col);
      g->ix[(size_t)r * g->nc + c] = e.idx;
    }
    free(g->l);
    g->l = NULL;
  }
  for (int i = 0; i < M->ng; i++)
    for (int j = 0; j < i; j++)
      if (match(M->g + i, M->g + j)) {
        Group *a = M->g + i, *b = M->g + j;
        if (a->nc != b->nc || memcmp(a->c, b->c, sizeof(Key) * a->nc))
          return 3;
      }
  return 0;
}
static void release(Model *M) {
  for (int i = 0; i < M->ng; i++) {
    Group *g = M->g + i;
    free(g->ix);
    free(g->r);
    free(g->c);
    free(g->l);
  }
  free(M->flip);
  free(M->off);
  free(M->diag);
  free(M->det);
  free(M);
}
static inline double integral(Model *M, int i, int j, int k, int l,
                              double scale, double *bar) {
  if (((i ^ j) | (k ^ l)) & 1)
    return 0;
  int a = (i / 2 * M->n + j / 2) * M->m, b = (k / 2 * M->n + l / 2) * M->m;
  double v = 0;
  if (M->pair_density) {
    size_t h = (size_t)(a/M->m)*M->n*M->n+b/M->m;
    M->pair_density[h] += scale;
    return 0;
  }
  if (bar) {
    for (int u = 0; u < M->m; u++) {
      if (u < M->m) {
        bar[M->n * M->n * M->m + a + u] += scale * M->B[b + u];
        bar[M->n * M->n * M->m + b + u] += scale * M->B[a + u];
      }
      bar[a + u] += scale * M->W[b + u];
      bar[b + u] += scale * M->W[a + u];
    }
  } else
    for (int u = 0; u < M->m; u++)
      v += M->B[a + u] * M->W[b + u];
  return v;
}
/* Convert the normal-ordered PH string L+ R to physical creators
   followed by annihilators. Crossings only give a phase, no contractions. */
static double entry(Model *M, Key a, int r, Key b, int s, double z, double *one,
                    double *two) {
  int x[2], y[2], i = 0, j = 0, neg = 0;
  for (int k = 0; k < r + s; k++) {
    int u =
        (int)(((k < r ? a : b) >> (10 * (k < r ? k : s + r - 1 - k))) & 1023) -
        1;
    int v = physical(M, u);
    if ((k < r) ^ hole(M, u)) {
      neg += j;
      x[i++] = v;
    } else
      y[j++] = v;
  }
  double t = neg % 2 ? -1 : 1;
  if (r + s == 2) {
    if ((x[0] ^ y[0]) & 1)
      return 0;
    int p = x[0] / 2 * M->n + y[0] / 2;
    if (one)
      one[p] += z * t;
    return t * M->f[p];
  }
  return t * (integral(M, x[0], y[1], x[1], y[0], t * z, two) -
              integral(M, x[0], y[0], x[1], y[1], -t * z, two));
}
static void gather(const int *ix, int n, const double *x, double *b) {
  for (int i = 0; i < n; i++) {
    int u = ix[i];
    b[i] = !u ? 0 : u > 0 ? x[u - 1] : -x[-u - 1];
  }
}
static void scatter(const int *ix, int n, double *x, const double *b) {
  for (int i = 0; i < n; i++) {
    int u = ix[i];
    if (u > 0)
      x[u - 1] += b[i];
    else if (u < 0)
      x[-u - 1] -= b[i];
  }
}
#define TILE 96
static int fast_apply(Model *, const double *, double *, double *, double *);
static int apply(Model *M, const double *x, double *y, double *one,
                 double *two) {
  if (M->fast)
    return fast_apply(M, x, y, one, two);
  if (!one)
    memset(y, 0, M->nd * sizeof(double));
  int max = 1;
  for (int i = 0; i < M->ng; i++)
    if (M->g[i].nc > max)
      max = M->g[i].nc;
  double *buf = malloc((size_t)(2 * max + TILE) * TILE * sizeof(double));
  if (!buf)
    return 1;
  double *L = buf, *R = L + TILE * max, *A = R + TILE * max;
  for (int i = 0; i < M->ng; i++)
    for (int j = 0; j < M->ng; j++) {
      Group *a = M->g + i, *b = M->g + j;
      if (!match(a, b))
        continue;
      int k = a->nc;
      for (int u = 0; u < a->nr; u += TILE) {
        int m = a->nr - u < TILE ? a->nr - u : TILE;
        if (one)
          gather(a->ix + u * k, m * k, y, L);
        else
          memset(L, 0, m * k * sizeof(double));
        for (int v = 0; v < b->nr; v += TILE) {
          int n = b->nr - v < TILE ? b->nr - v : TILE;
          gather(b->ix + v * k, n * k, x, R);
          if (one)
            cblas_dgemm(101, 111, 112, m, n, k, 1, L, k, R, k, 0, A, n);
          for (int p = 0; p < m; p++)
            for (int q = 0; q < n; q++)
              A[p * n + q] = entry(M, a->r[u + p], a->k, b->r[v + q], b->k,
                                   one ? A[p * n + q] : 0, one, two);
          if (!one)
            cblas_dgemm(101, 111, 111, m, k, n, 1, A, n, R, k, 1, L, k);
        }
        if (!one)
          scatter(a->ix + u * k, m * k, y, L);
      }
    }
  free(buf);
  return 0;
}
static double dot(int n, const double *x, const double *y) {
  double r = 0;
  for (int i = 0; i < n; i++)
    r += x[i] * y[i];
  return r;
}
static void spin(Model *M, double *x, double *y) {
  if (M->fast) {
    memset(y, 0, M->nd * sizeof(double));
    return;
  }
  for (int i = 0; i < M->nd; i++) {
    double v = sqrt(M->off[i + 1] - M->off[i]) * x[i];
    for (int j = M->off[i]; j < M->off[i + 1]; j++)
      v += x[M->flip[j]];
    y[i] = v;
  }
}
static void project(Model *M, double *x, double *y) {
  if (M->fast)
    return;
  for (int s = 1; s <= 3 + M->rank; s++) {
    spin(M, x, y);
    for (int i = 0; i < M->nd; i++)
      x[i] -= y[i] / (s * (s + 1));
  }
}
void *obm_mr_new(int n, int c, int rank, int m, double *f, double *B,
                  double *W, int *info) {
  if (n < 6 || c < 0 || n < c + 6 || rank < 0 || rank > 2 || n > 500 || m < 1)
    return NULL;
  Model *M = calloc(1, sizeof(Model));
  if (!M)
    return NULL;
  M->n = n;
  M->c = c;
  M->v = n - c - 6;
  M->rank = rank;
  M->m = m;
  M->f = f;
  M->B = B;
  M->W = W;
  info[0] = basis_ci(M);
  info[1] = M->nd;
  info[2] = M->ncs;
  if (!info[0])
    info[0] = links(M);
  if (!info[0])
    info[0] = prepare(M);
  if (info[0]) {
    release(M);
    return NULL;
  }
  return M;
}
static void fast_free(Model *);
void obm_mr_free(Model *M) {
  if (M->fast)
    fast_free(M);
  else
    release(M);
}
int obm_mr_apply(Model *M, double *x, double *y, double *one, double *two) {
  return apply(M, x, y, one, two);
}
void obm_mr_keys(Model *M, Key *z) { memcpy(z, M->det, M->nd * sizeof(Key)); }
void obm_mr_project(Model *M, double *x, double *y) { project(M, x, y); }
extern void dsyevd_(char *, char *, int *, double *, int *, double *, double *,
                    int *, int *, int *, int *);
/* The Hessian requests eigenvectors close to machine precision. A
 * long CSF dot product can otherwise dominate the projected residual. */
static double ritz_dot(Model *M, const double *x, const double *y) {
  if (!M->precise_ritz) return dot(M->nd, x, y);
  long double r=0;
  for(int i=0;i<M->nd;i++) r+=(long double)x[i]*y[i];
  return (double)r;
}
static int addvec(Model *M, int l, double *V, double *AV, double *t) {
  int n = M->nd;
  double *x = V + (size_t)n * l;
  project(M, x, t);
  for (int p = 0; p < 2; p++)
    for (int i = 0; i < l; i++) {
      double *y = V + (size_t)i * n, s = ritz_dot(M, x, y);
      for (int j = 0; j < n; j++)
        x[j] -= s * y[j];
    }
  double norm = sqrt(ritz_dot(M, x, x));
  if (norm < 1e-14)
    return 0;
  for (int i = 0; i < n; i++)
    x[i] /= norm;
  if (apply(M, x, AV + (size_t)n * l, NULL, NULL))
    return -1;
  return 1;
}
static void diagonal(Model *M) {
  if (M->fast)
    return;
  int n = M->n;
  double d[n * n];
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      d[i * n + j] = integral(M, 2 * i, 2 * i, 2 * j, 2 * j, 0, NULL);
  for (int i = 0; i < M->nd; i++) {
    int a[12], k = decode(M, M->det[i], a);
    double v = 0;
    for (int j = 0; j < k; j++) {
      int u = physical(M, a[j]) / 2, s = hole(M, a[j]) ? -1 : 1;
      v += s * M->f[u * n + u];
      for (int t = 0; t < j; t++) {
        int w = physical(M, a[t]) / 2;
        v += s * (hole(M, a[t]) ? -1 : 1) *
             (d[u * n + w] -
              (u == w ? 0
                      : .5 * integral(M, 2 * u, 2 * w, 2 * w, 2 * u, 0, NULL)));
      }
    }
    M->diag[i] = v;
  }
}
/* Thick restart, spin projection of each proposed expansion direction. */
int obm_mr_solve(Model *M, int cap, int steps, double tol, double *E,
                  double *roots, double *stat, int warm) {
  int n = M->nd, rc = 5, l = 0;
  if (!(tol > 0.) || !isfinite(tol) || cap < 8 || cap > 256 || !roots || !stat || !E)
    return 1;
  size_t count = (size_t)n * cap;
  double *buf = calloc(2 * count + (size_t)7 * n, sizeof(double));
  if (!buf)
    return 2;
  double *V = buf, *AV = V + count, *r = AV + count, *tmp = r + 2 * n,
         *hold = tmp + n;
  double h[cap * cap], u[cap * cap], w[cap], work[2 * cap * cap + 6 * cap + 1];
  int iw[5 * cap + 3];
  int lw = 2 * cap * cap + 6 * cap + 1, li = 5 * cap + 3;
  diagonal(M);
  for (int i = 0; i < 4; i++) {
    double *x = V + (size_t)n * l;
    if (warm && i < 2)
      memcpy(x, roots + i * n, n * sizeof(double));
    else {
      unsigned a = 157 + i;
      for (int j = 0; j < n; j++) {
        a = a * 1664525u + 1013904223u;
        x[j] = (a / 4294967296. - .5) * .001 / sqrt(n);
      }
      int key = i == 0 ? 63 : i == 1 ? 95 : i == 2 ? 207 : 303;
      int id = M->fast ? i : find(M->det, n, key);
      if (id < n)
        x[id] += 1;
    }
    int ok = addvec(M, l, V, AV, tmp);
    if (ok < 0) {
      rc = 2;
      goto end;
    }
    l += ok;
  }
  int have = 0;
  for (int it = 0; it < steps; it++) {
    for (int i = have; i < l; i++)
      for (int j = 0; j <= i; j++)
        h[i * cap + j] = h[j * cap + i] =
            ritz_dot(M, V + (size_t)i * n, AV + (size_t)j * n);
    have = l;
    for (int i = 0; i < l; i++)
      memcpy(u + i * l, h + i * cap, l * sizeof(double));
    int err = 0;
    dsyevd_("V", "U", &l, u, &l, w, work, &lw, iw, &li, &err);
    if (err) {
      rc = 3;
      goto end;
    }
    int good = 0;
    for (int k = 0; k < 2; k++) {
      E[k] = w[k];
      double *x = roots + k * n, *y = r + k * n;
      memset(x, 0, n * sizeof(double));
      memset(y, 0, n * sizeof(double));
      for (int j = 0; j < l; j++) {
        double c = u[k * l + j];
        for (int i = 0; i < n; i++) {
          x[i] += c * V[(size_t)j * n + i];
          y[i] += c * AV[(size_t)j * n + i];
        }
      }
      for (int i = 0; i < n; i++)
        y[i] -= w[k] * x[i];
      stat[k] = sqrt(ritz_dot(M, y, y));
      good += stat[k] < tol;
      spin(M, x, tmp);
      stat[2 + k] = sqrt(ritz_dot(M, tmp, tmp));
    }
    stat[4] = it + 1;
    if (good == 2) {
      rc = 0;
      goto end;
    }
    if (l + 2 > cap) {
      for (int q = 0; q < 2; q++) {
        double *A = q ? AV : V;
        cblas_dgemm(101, 111, 111, 4, n, l, 1, u, l, A, n, 0, hold, n);
        memcpy(A, hold, (size_t)4 * n * sizeof(double));
      }
      l = 4;
      have = 0;
    }
    int before = l;
    for (int k = 0; k < 2; k++)
      if (stat[k] >= tol) {
        for (int i = 0; i < n; i++) {
          double d = w[k] - M->diag[i];
          V[(size_t)l * n + i] =
              (r[k * n + i] / stat[k]) / (fabs(d) < .04 ? copysign(.04, d) : d);
        }
        int ok = addvec(M, l, V, AV, tmp);
        if (ok < 0) {
          rc = 2;
          goto end;
        }
        l += ok;
      }
    if (before == l) {
      rc = 4;
      goto end;
    }
  }
end:
  free(buf);
  return rc;
}
#include "csf.h"
#include "fast.h"
#include "fastrev.h"
#include "../hessian/cp.h"
