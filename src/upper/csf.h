// Exact spin projector in each spatial occupation block.
// Singlet basis = successive Clebsch-Gordan couplings on individual spins.
typedef struct {
  int t[14], v[14], n, sec;
} Row;
typedef struct {
  int a, b, key, sign;
} Event;
typedef struct {
  int i, j;
  double v;
} Weight;
typedef struct {
  int code, n;
  Weight *w;
} Op;
typedef struct obm_plan {
  Key occupations[959];
  int count[4], phase[959], pivot[959];
  double norm[959];
  Row rows[2850];
  Op *ops;
  int nops;
} Plan;
static int sect(Key z) { return !!((z >> 12) & 1023) + 2 * !!(z >> 32); }
static int base[5] = {0, 175, 385, 595, 959};
static int spinrows(Model *M, Plan *P) {
  for (int i = 0; i < M->nd; i++) {
    int a[12], n = decode(M, M->det[i], a), s = sect(M->det[i]), sp = 0, k = 0;
    Row *row = P->rows + i;
    row->sec = s;
    for (int j = 0; j < n; j++) {
      if (j + 1 < n && a[j] / 2 == a[j + 1] / 2) {
        j++;
        continue;
      }
      sp |= (a[j] & 1) << k++;
    }
    int id = i;
    for (int j = 0; j < i; j++) {
      Key a0 = M->det[i], b0 = M->det[j], mask = 0x555;
      if (sect(b0) == s &&
          ((a0 | (a0 >> 1)) & mask) == ((b0 | (b0 >> 1)) & mask) &&
          ((a0 & (a0 >> 1)) & mask) == ((b0 & (b0 >> 1)) & mask)) {
        id = j;
        break;
      }
    }
    for (int path = 0, num = 0; path < (1 << k); path++) {
      int h = 0, m = 0;
      int z = 1;
      for (int j = 0; j < k; j++) {
        int up = !(sp >> j & 1), inc = !(path >> j & 1);
        int v = inc ? (h + (up ? m : -m) + 2) / 2 : (h + (up ? -m : m)) / 2;
        if (z)
          z *= v > 0 ? v * (!inc && up ? -1 : 1) : 0;
        h += inc ? 1 : -1;
        m += up ? 1 : -1;
        if (h < 0)
          break;
      }
      if (h)
        continue;
      int l = id == i ? base[s] + P->count[s]++ : P->rows[id].t[num];
      if (num >= 14 || l >= base[s + 1])
        return 1;
      row->t[num++] = l;
      if (z) {
        int h0 = abs(z), a0 = 1;
        for (int d = 2; d * d <= h0; d++)
          while (h0 % (d * d) == 0) {
            h0 /= d * d;
            a0 *= d;
          }
        if (!P->norm[l]) {
          P->phase[l] = h0;
          P->pivot[l] = i;
          P->occupations[l] = M->det[i];
        }
        if (P->phase[l] != h0)
          return 2;
        P->norm[l] += a0 * a0;
        row->v[num - 1] = z < 0 ? -a0 : a0;
      }
      row->n = num;
    }
  }
  return 0;
}
static int ecmp(const void *a, const void *b) {
  const Event *x = a, *y = b;
  return x->key - y->key;
}
static int emit(Event **e, int *len, int *cap, int a, int b, int key,
                int sign) {
  if (*len == *cap) {
    int k = *cap ? *cap * 2 : 16384;
    Event *t = realloc(*e, k * sizeof(Event));
    if (!t)
      return 1;
    *e = t;
    *cap = k;
  }
  (*e)[(*len)++] = (Event){a, b, key, sign};
  return 0;
}
static int paircode(int a, int b) { return a < b ? a + 11 * b : b + 11 * a; }
static int code4(int i, int j, int k, int l) {
  int a = paircode(i, j), b = paircode(k, l);
  return 121 + (a < b ? a + 121 * b : b + 121 * a);
}
static int events(Model *M, Plan *P, Event **ev, int *len) {
  int cap = 0;
  for (int i = 0; i < M->ng; i++)
    for (int j = 0; j < M->ng; j++) {
      Group *a = M->g + i, *b = M->g + j;
      if (!match(a, b))
        continue;
      int r = a->k, s = b->k;
      for (int u = 0; u < a->nr; u++)
        for (int v = 0; v < b->nr; v++) {
          int x[2], y[2], p = 0, q = 0, neg = 0;
          for (int k = 0; k < r + s; k++) {
            int l = ((k < r ? a->r[u] : b->r[v]) >>
                         (10 * (k < r ? k : s + r - 1 - k)) &
                     1023) -
                    1;
            int d = l < 12 ? 1 + l / 2 : 7 + 2 * (k >= r) + (l >= 14);
            int t = 2 * d + (physical(M, l) & 1);
            if ((k < r) ^ hole(M, l)) {
              neg += q;
              x[p++] = t;
            } else
              y[q++] = t;
          }
          for (int z = 0; z < a->nc; z++) {
            int l = a->ix[u * a->nc + z], h = b->ix[v * b->nc + z];
            if (!l || !h)
              continue;
            int sign = (neg + (l < 0) + (h < 0)) % 2 ? -1 : 1;
            l = abs(l) - 1;
            h = abs(h) - 1;
            int off = 16000 * (4 * P->rows[l].sec + P->rows[h].sec);
            if (r + s == 2) {
              if (!((x[0] ^ y[0]) & 1) &&
                  emit(ev, len, &cap, l, h, off + x[0] / 2 + 11 * (y[0] / 2),
                       sign))
                return 1;
            } else
              for (int t = 0; t < 2; t++)
                if (!(((x[0] ^ y[t]) | (x[1] ^ y[1 - t])) & 1) &&
                    emit(ev, len, &cap, l, h,
                         off +
                             code4(x[0] / 2, y[t] / 2, x[1] / 2, y[1 - t] / 2),
                         t ? sign : -sign))
                  return 1;
          }
        }
    }
  return 0;
}
static Plan *plan_new(void) {
  int info[3];
  Model *M = obm_mr_new(8, 1, 1, 1, (double[64]){0}, NULL, NULL, info);
  if (!M)
    return NULL;
  Plan *P = calloc(1, sizeof(Plan));
  Event *e = NULL;
  int ne = 0;
  if (!P || spinrows(M, P) || events(M, P, &e, &ne)) {
    release(M);
    free(P);
    free(e);
    return NULL;
  }
  release(M);
  qsort(e, ne, sizeof(Event), ecmp);
  int *acc = calloc(959 * 959, sizeof(int)),
      *list = malloc(959 * 959 * sizeof(int));
  char *seen = calloc(959 * 959, 1);
  P->ops = calloc(16000 * 16, sizeof(Op));
  if (!acc || !list || !seen || !P->ops)
    goto fail;
  for (int i = 0; i < ne;) {
    int code = e[i].key, k = 0;
    do {
      Row *a = P->rows + e[i].a, *b = P->rows + e[i].b;
      for (int j = 0; j < a->n; j++)
        if (a->v[j])
          for (int h = 0; h < b->n; h++)
            if (b->v[h]) {
              int u = a->t[j] * 959 + b->t[h];
              if (!seen[u]) {
                seen[u] = 1;
                list[k++] = u;
              }
              acc[u] += a->v[j] * b->v[h] * e[i].sign;
            }
      i++;
    } while (i < ne && e[i].key == code);
    Op *o = P->ops + P->nops;
    o->code = code;
    o->w = malloc(k * sizeof(Weight));
    if (!o->w)
      goto fail;
    for (int j = 0; j < k; j++) {
      int u = list[j], a = u / 959, b = u % 959;
      if (acc[u])
        o->w[o->n++] =
            (Weight){a - base[code / 64000], b - base[code / 16000 % 4],
                     acc[u] / sqrt(P->norm[a] * P->norm[b])};
      seen[u] = 0;
      acc[u] = 0;
    }
    if (o->n)
      P->nops++;
    else
      free(o->w);
  }
  free(acc);
  free(list);
  free(seen);
  free(e);
  return P;
fail:
  free(acc);
  free(list);
  free(seen);
  free(e);
  for (int i = 0; i < P->nops; i++)
    free(P->ops[i].w);
  free(P->ops);
  free(P);
  return NULL;
}
void obm_mr_plan_free(Plan *P) {
  if (P) {
    for (int i = 0; i < P->nops; i++)
      free(P->ops[i].w);
    free(P->ops);
    free(P);
  }
}
void *obm_mr_plan(int *count) {
  Plan *P = plan_new();
  if (!P)
    return NULL;
  for (int i = 0; i < 4; i++)
    count[i] = P->count[i];
  count[4] = P->nops;
  for (int i = 0; i < P->nops; i++)
    count[5] += P->ops[i].n;
  return P;
}
