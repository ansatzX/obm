// CSF channels with zero, one or two external spectator indices.
typedef struct {
  int a, b, l, r, mask, h, k, p[4], m, n, d;
  double *A;
  Op *op;
} Term;
typedef struct {
  Plan *P;
  int start[4], dim[4], sz[4], nt;
  Term *t;
  double *buf;
  double *X, *G, *U;
  int na, *off;
} Fast;
static int size0(Model *M, int mask) {
  return (mask & 1 ? M->c : 1) * (mask & 2 ? M->v : 1);
}
static int orbital(Model *M, int t, int mask, int i, int j) {
  if (t < 7)
    return M->c + t - 1;
  int u = t >= 9 ? j : i;
  if (t & 1)
    return u / ((mask & (t == 7 ? 2 : 8)) ? M->v : 1);
  return M->c + 6 + u % M->v;
}
static double coeff(Model *M, Term *T, int i, int j, double v, double *one,
                    double *two) {
  int p[4];
  for (int k = 0; k < T->k; k++)
    p[k] = orbital(M, T->p[k], T->mask, i, j);
  if (T->k == 2) {
    int h = p[0] * M->n + p[1];
    if (one)
      one[h] += v;
    return M->f[h];
  }
  return integral(M, 2 * p[0], 2 * p[1], 2 * p[2], 2 * p[3], v, two);
}
static inline int offset0(Model *M, int subset, int spectator, int i, int j) {
  if (spectator == 1 && subset == 2)
    return j * M->v + i;
  return i * size0(M, spectator) + j;
}
static int init_fast(Model *M) {
  Fast *F = M->fast;
  Plan *P = F->P;
  int d = 0;
  for (int i = 0; i < 4; i++) {
    F->start[i] = d;
    F->dim[i] = base[i + 1] - base[i];
    F->sz[i] = size0(M, i);
    d += F->dim[i] * F->sz[i];
  }
  M->nd = M->ncs = d;
  M->diag = calloc(d, sizeof(double));
  F->t = calloc(P->nops, sizeof(Term));
  F->buf =
      calloc((size_t)4 * d + 2 * M->n * M->n + 2 * M->m * 364, sizeof(double));
  if (!M->diag || !F->t || !F->buf)
    return 1;
  int dense[4][4] = {{0}};
  for (int u = 0; u < P->nops; u++) {
    Op *o = P->ops + u;
    int a = o->code / 64000, b = o->code / 16000 % 4, code = o->code % 16000;
    Term T = {.a = a, .b = b, .op = o};
    T.k = code >= 121 ? 4 : 2;
    if (T.k == 4)
      code -= 121;
    for (int i = 0; i < T.k; i++) {
      T.p[i] = code % 11;
      code /= 11;
      if (T.p[i] >= 7)
        T.mask |= 1 << (T.p[i] - 7);
    }
    T.l = T.mask & 3;
    T.r = T.mask >> 2;
    T.h = a ^ T.l;
    if (T.h != (b ^ T.r))
      return 2;
    T.m = size0(M, T.l);
    T.n = size0(M, T.r);
    T.d = size0(M, T.h);
    if (!T.m || !T.n || !T.d)
      continue;
    int k = bits(T.mask), m = T.m, n = T.n;
    if (k < 2) {
      m *= F->dim[a];
      n *= F->dim[b];
    }
    Term *t = F->t + F->nt;
    if (k < 2 && dense[a][b])
      t = F->t + dense[a][b] - 1;
    else {
      *t = T;
      F->nt++;
      if (k < 2)
        dense[a][b] = F->nt;
      if (k < 4) {
        t->A = calloc(m * n, sizeof(double));
        if (!t->A)
          return 1;
      }
    }
    if (k == 4)
      continue;
    for (int i = 0; i < T.m; i++)
      for (int j = 0; j < T.n; j++) {
        double z = coeff(M, &T, i, j, 0, NULL, NULL);
        if (k >= 2)
          t->A[i * n + j] = z;
        if (k < 2 || (a == b && i == j)) {
          for (int h = 0; h < o->n; h++) {
            Weight w = o->w[h];
            double y = w.v * z;
            if (k < 2)
              t->A[(w.i * T.m + i) * n + w.j * T.n + j] += y;
            if (a == b && i == j && w.i == w.j)
              for (int r = 0; r < T.d; r++)
                M->diag[F->start[a] + w.i * F->sz[a] +
                        offset0(M, T.l, T.h, i, r)] += y;
          }
        }
      }
  }
  return 0;
}
static void reorder(Model *M, int dim, int s, int h, const double *x, double *y,
                    int add) {
  int a = size0(M, s), b = size0(M, h);
  for (int k = 0; k < dim; k++)
    for (int i = 0; i < a; i++)
      for (int j = 0; j < b; j++) {
        int u = k * a * b + offset0(M, s, h, i, j), v = (k * a + i) * b + j;
        if (add)
          y[u] += x[v];
        else
          y[v] = x[u];
      }
}
static void gem(int a, int b, int m, int n, int k, const double *x,
                const double *y, double *z, int add) {
  cblas_dgemm(101, 111 + a, 111 + b, m, n, k, 1, x, a ? m : k, y, b ? k : n,
              add, z, n);
}
static void act(Op *o, int n, const double *x, double *y, int trans) {
  for (int l = 0; l < o->n; l++) {
    Weight w = o->w[l];
    double *z = y + (trans ? w.j : w.i) * n;
    const double *v = x + (trans ? w.i : w.j) * n;
    for (int i = 0; i < n; i++)
      z[i] += w.v * v[i];
  }
}
static void external(Model *, Term *, const double *, double *, double *);
static int fast_pull(Model *, const double *, const double *, double *,
                     double *);
static int fast_apply(Model *M, const double *x, double *y, double *one,
                      double *two) {
  Fast *F = M->fast;
  if (one)
    return fast_pull(M, x, y, one, two);
  memset(y, 0, M->nd * sizeof(double));
  double *p = F->buf, *q = p + M->nd, *r = q + M->nd;
  for (int it = 0; it < F->nt; it++) {
    Term *t = F->t + it;
    int a = t->a, b = t->b, m = t->m, n = t->n, d = t->d, da = F->dim[a],
        db = F->dim[b], k = bits(t->mask);
    const double *X = x + F->start[b];
    double *Y = y + F->start[a];
    if (k == 4) {
      external(M, t, X, Y, NULL);
      continue;
    }
    if (k < 2) {
      if (t->r == 2 && t->h == 1) {
        reorder(M, db, t->r, t->h, X, p, 0);
        X = p;
      }
      if (t->l == 2 && t->h == 1) {
        gem(0, 0, da * m, d, db * n, t->A, X, q, 0);
        reorder(M, da, t->l, t->h, q, Y, 1);
      } else
        gem(0, 0, da * m, d, db * n, t->A, X, Y, 1);
    } else if (d == 1) {
      if (n <= m) {
        memset(p, 0, da * n * sizeof(double));
        act(t->op, n, X, p, 0);
        gem(0, 1, da, m, n, p, t->A, Y, 1);
      } else {
        gem(0, 1, db, m, n, X, t->A, q, 0);
        act(t->op, m, q, Y, 0);
      }
    } else {
      if (t->h == 1)
        gem(0, 1, db * d, m, n, X, t->A, q, 0);
      else
        for (int j = 0; j < db; j++)
          gem(0, 0, m, d, n, t->A, X + j * n * d, q + j * m * d, 0);
      act(t->op, m * d, q, Y, 0);
    }
  }
  (void)r;
  return 0;
}
static void external(Model *M, Term *T, const double *x, double *y,
                     double *bar) {
  Fast *F = M->fast;
  int c = M->c, v = M->v, n = M->n, t = M->m, l = c * v;
  double *p = F->buf, *q = p + M->nd, *r = q + M->nd;
  memset(p, 0, 364 * l * sizeof(double));
  act(T->op, l, x, p, 0);
  int K = (T->p[0] % 2) == (T->p[1] % 2);
  if (bar)
    return;
  /* A differentiated MO integral need not be representable by a
     single AO transformation. Apply its factored form directly. */
  if (!F->X) {
    double *a = malloc((size_t)l*l*sizeof(double));
    if (!a) { y[0]=NAN; return; }
    for(int i=0;i<l;i++)for(int j=0;j<l;j++)
      a[i*l+j]=coeff(M,T,i,j,0,NULL,NULL);
    gem(0,1,364,l,l,p,a,y,1);
    free(a);
    return;
  }
  if (!K) {
    double *b = q, *w = r, *u = r + M->nd;
    if ((size_t)l * t > (size_t)M->nd) {
      b = malloc((size_t)2 * l * t * sizeof(double));
      if (!b) {
        y[0] = NAN;
        return;
      }
      w = b + l * t;
    }
    for (int i = 0; i < c; i++) {
      memcpy(b + i * v * t, M->B + (i * n + c + 6) * t, v * t * sizeof(double));
      memcpy(w + i * v * t, M->W + (i * n + c + 6) * t, v * t * sizeof(double));
    }
    gem(0, 0, 364, t, l, p, b, u, 0);
    gem(0, 1, 364, l, t, u, w, y, 1);
    if (b != q)
      free(b);
    return;
  }
  double *tmp = q, *ao = tmp + n * n, *out = ao + n * n;
  int na = F->na, *f = F->off;
  for (int k = 0; k < 364; k++) {
    cblas_dgemm(101, 111, 111, n, v, c, 1, F->X, n, p + k * l, v, 0, tmp, v);
    cblas_dgemm(101, 111, 112, n, n, v, 1, tmp, v, F->X + c + 6, n, 0, ao, n);
    const double *U = F->U;
    for (int a = 0; a < na; a++) {
      int z = f[a + 1] - f[a];
      for (int i = f[a]; i < f[a + 1]; i++)
        for (int b = 0; b < na; b++) {
          double g = F->G[a * na + b];
          for (int j = f[b]; j < f[b + 1]; j++)
            out[i * n + j] = g * ao[i * n + j];
        }
      for (int i = 0; i < z; i++)
        for (int j = 0; j < z; j++)
          for (int h = 0; h < z; h++)
            for (int s = 0; s < z; s++)
              out[(f[a] + i) * n + f[a] + h] +=
                  (*U++) * ao[(f[a] + j) * n + f[a] + s];
    }
    cblas_dgemm(101, 112, 111, c, n, n, 1, F->X, n, out, n, 0, tmp, n);
    cblas_dgemm(101, 111, 111, c, v, n, 1, tmp, n, F->X + c + 6, n, 1,
                y + k * l, v);
  }
}
static void fast_free(Model *M) {
  Fast *F = M->fast;
  for (int i = 0; i < F->nt; i++)
    free(F->t[i].A);
  free(F->buf);
  free(F->t);
  free(F);
  free(M->diag);
  free(M);
}
void *obm_mr_fast(Plan *P, int n, int c, int m, double *f, double *B,
                   double *W, double *X, double *G, double *U, int na, int *off,
                   int *info) {
  if (!P || c < 0 || n < c + 6 || n > 500)
    return NULL;
  Model *M = calloc(1, sizeof(Model));
  Fast *F = calloc(1, sizeof(Fast));
  if (!M || !F) {
    free(M);
    free(F);
    return NULL;
  }
  M->n = n;
  M->m = m;
  M->c = c;
  M->v = n - c - 6;
  M->f = f;
  M->B = B;
  M->W = W;
  M->fast = F;
  F->P = P;
  F->X = X;
  M->precise_ritz = !X;
  F->G = G;
  F->U = U;
  F->na = na;
  F->off = off;
  info[0] = init_fast(M);
  info[1] = M->nd;
  info[2] = F->nt;
  if (info[0]) {
    fast_free(M);
    return NULL;
  }
  return M;
}
void obm_mr_occ(Plan *P, Key *occ) {
  memcpy(occ, P->occupations, 959 * sizeof(Key));
}
