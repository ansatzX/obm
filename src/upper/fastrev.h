/* Transpose the density factor contraction. The two output panels store
   the derivatives wrt raw pairs and the unweighted metric response. */
static int ext_pull(Model *M, Term *T, const double *x, const double *y,
                    double *bar) {
  Fast *F = M->fast;
  int c = M->c, v = M->v, n = M->n, t = M->m, l = c * v, dim = 364;
  int K = (T->p[0] % 2) == (T->p[1] % 2);
  double *p = F->buf, *q = p + M->nd;
  memset(p, 0, dim * l * sizeof(double));
  act(T->op, l, x, p, 0);
  if (M->pair_density) {
    double *a = malloc((size_t)l*l*sizeof(double));
    if (!a) return 1;
    gem(1,0,l,l,dim,y,p,a,0);
    for(int i=0;i<l;i++)for(int j=0;j<l;j++)
      coeff(M,T,i,j,a[i*l+j],NULL,NULL);
    free(a);
    return 0;
  }
  if (!K) {
    double *b = malloc((size_t)(2 * l + dim) * t * sizeof(double));
    if (!b)
      return 1;
    double *w = b + l * t, *u = w + l * t;
    for (int pass = 0; pass < 2; pass++) {
      const double *base0 = pass ? M->B : M->W;
      double *out = bar + pass * n * n * t;
      for (int i = 0; i < c; i++)
        memcpy(b + i * v * t, base0 + (i * n + c + 6) * t,
               v * t * sizeof(double));
      gem(0, 0, dim, t, l, p, b, u, 0);
      gem(1, 0, l, t, dim, y, u, w, 0);
      gem(0, 0, dim, t, l, y, b, u, 0);
      gem(1, 0, l, t, dim, p, u, w, 1);
      for (int i = 0; i < c; i++)
        for (int j = 0; j < v * t; j++)
          out[(i * n + c + 6) * t + j] += w[i * v * t + j];
    }
    free(b);
    return 0;
  }
  // X,Y as [spin,hole,particle]. Apply the complementary factor to
  // one external index and contract over spin and the second index.
  double *tmp = malloc((size_t)(3 * l * dim + 3 * n * n) * sizeof(double));
  if (!tmp)
    return 1;
  for (int dir = 0; dir < 2; dir++) {
    int a = dir ? v : c, b = dir ? c : v, i0 = dir ? c + 6 : 0,
        j0 = dir ? 0 : c + 6;
    double *X = tmp, *Y = X + l * dim, *Z = Y + l * dim, *B = Z + l * dim,
           *A = B + b * b;
    for (int h = 0; h < dim; h++)
      for (int i = 0; i < a; i++)
        for (int j = 0; j < b; j++) {
          int from = h * l + (dir ? j * v + i : i * v + j),
              to = (h * b + j) * a + i;
          X[to] = p[from];
          Y[to] = y[from];
        }
    for (int pass = 0; pass < 2; pass++) {
      double *out = bar + pass * n * n * t;
      const double *src = pass ? M->B : M->W;
      for (int u = 0; u < t; u++) {
        for (int i = 0; i < b; i++)
          for (int j = 0; j < b; j++)
            B[i * b + j] = src[((i + j0) * n + j + j0) * t + u];
        for (int h = 0; h < dim; h++)
          gem(0, 0, b, a, b, B, X + h * l, Z + h * l, 0);
        gem(1, 0, a, a, dim * b, Y, Z, A, 0);
        for (int i = 0; i < a; i++)
          for (int j = 0; j < a; j++)
            out[((i + i0) * n + j + i0) * t + u] += A[i * a + j];
      }
    }
  }
  free(tmp);
  (void)q;
  return 0;
}
static int fast_pull(Model *M, const double *x, const double *y, double *one,
                     double *two) {
  Fast *F = M->fast;
  Plan *P = F->P;
  double *p = F->buf, *q = p + M->nd, *r = q + M->nd;
  int old = -1;
  double *cache = NULL;
  for (int it = 0; it < P->nops; it++) {
    Op *o = P->ops + it;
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
    int m = size0(M, T.l), n = size0(M, T.r), d = size0(M, T.h), da = F->dim[a],
        db = F->dim[b];
    if (!m || !n || !d)
      continue;
    int k = bits(T.mask);
    const double *X = x + F->start[b], *Y = y + F->start[a];
    if (k == 4) {
      if (ext_pull(M, &T, X, Y, two)) {
        free(cache);
        return 1;
      }
      continue;
    }
    if (k < 2) {
      int key = 16 * (4 * a + b) + T.mask;
      if (key != old) {
        old = key;
        free(cache);
        cache = malloc((size_t)da * m * db * n * sizeof(double));
        if (!cache)
          return 1;
        if (T.r == 2 && T.h == 1) {
          reorder(M, db, T.r, T.h, X, p, 0);
          X = p;
        }
        if (T.l == 2 && T.h == 1) {
          reorder(M, da, T.l, T.h, Y, q, 0);
          Y = q;
        }
        gem(0, 1, da * m, db * n, d, Y, X, cache, 0);
      }
      for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
          double s = 0;
          for (int u = 0; u < o->n; u++) {
            Weight w = o->w[u];
            s += w.v * cache[(w.i * m + i) * db * n + w.j * n + j];
          }
          coeff(M, &T, i, j, s, one, two);
        }
    } else {
      if (n <= m) {
        memset(p, 0, da * n * d * sizeof(double));
        act(o, n * d, X, p, 0);
        if (d == 1 || T.h == 1)
          gem(1, 0, m, n, da * d, Y, p, r, 0);
        else
          for (int i = 0; i < da; i++)
            gem(0, 1, m, n, d, Y + i * m * d, p + i * n * d, r, i > 0);
      } else {
        memset(p, 0, db * m * d * sizeof(double));
        act(o, m * d, Y, p, 1);
        if (d == 1 || T.h == 1)
          gem(1, 0, m, n, db * d, p, X, r, 0);
        else
          for (int i = 0; i < db; i++)
            gem(0, 1, m, n, d, p + i * m * d, X + i * n * d, r, i > 0);
      }
      for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
          coeff(M, &T, i, j, r[i * n + j], one, two);
    }
  }
  free(cache);
  return 0;
}
