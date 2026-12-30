// Included by ex2.c. A response workspace lives for one call, shared by all
// RHS.
_Thread_local Response *capture;
_Thread_local const double *aes_kernel;
static _Thread_local Response *cached;
void release_response(void) {
  if (cached) {
    free(cached->a);
    free(cached->first);
    free(cached);
    cached = NULL;
  }
}
extern double gx_fixed(const G *, const double *, double *, double *);
static int initialize(const G *g, const double *p) {
  int n = g->n, m = g->m, l = m * m, s = g->s;
  Response *r = calloc(1, sizeof(*r));
  if (!r)
    return 1;
  cached = r;
  r->a = calloc(24 * l + 9 * s + s * s + 5 * n * n + 80 * n, sizeof(double));
  r->first = calloc(n + 2 + m + l, sizeof(int));
  if (!r->a || !r->first)
    return 1;
  r->row = r->first + n + 1;
  r->col = r->row + m + 1;
  int count = 0;
  for (int i = 0; i < m; i++) {
    r->row[i] = count;
    for (int j = 0; j < m; j++) {
      int u = i * m + j, live = g->S[u] != 0;
      for (int k = 0; k < 3 && !live; k++)
        live = g->D[k * l + u] != 0;
      for (int k = 0; k < 6 && !live; k++)
        live = g->Q[k * l + u] != 0;
      if (live)
        r->col[count++] = j;
    }
  }
  r->row[m] = count;
  r->b = r->a + l;
  r->ps = r->b + l;
  r->sps = r->ps + l;
  r->q = r->sps + l;
  r->es = r->q + s;
  r->atom = r->es + s * s;
  r->gk = r->atom + n * n;
  r->work = r->gk + 4 * n * n;
  capture = r;
  double e = gx_fixed(g, p, r->work, NULL);
  capture = NULL;
  return !isfinite(e);
}
int panel_kernel(const G *g,const double*P,const double*all,double*dst,int nr){
 int n=g->n,m=g->m,l=m*m,s=g->s,L=nr*l;
 if(!cached&&initialize(g,P))return 1;
 Response*r=cached;
 double *T0=r->work,*Y0=T0+L,*B0=Y0+L,*X0=B0+L,*Z0=X0+L,*V0=Z0+L;
 wide(m,nr,0,all,g->S,T0);
 flip_panel(m,nr,T0,Z0);
 wide(m,nr,0,Z0,g->S,Y0);
 for(int lane=0;lane<nr;lane++){
 int o=lane*l;
 const double*R=all+o;
 double *F=dst+o,*t=T0+o,*y=Y0+o,*b=B0+o,*x=X0+o;
 double*v=V0+lane*(2*s+20*n),*q=v+s,*z=q+s,*w=z+10*n;
  memset(v, 0, (2 * s + 20 * n) * sizeof(double));
  for (int i = 0; i < m; i++) {
    int h = g->shell[i], a = g->atom[h];
    for (int k = 0; k < 10; k++) {
      int u = k == 0 ? h : k < 4 ? 3 * a + k - 1 : 3 * n + 6 * a + k - 4;
      const double *d = (k == 0  ? g->S
                         : k < 4 ? g->D + (k - 1) * l
                                 : g->Q + (k - 4) * l) +
                        i * m;
      double sum = 0;
      if (r->row[i + 1] - r->row[i] == m) {
        for (int j = 0; j < m; j++)
          sum += R[i * m + j] * d[j];
      } else
        for (int h0 = r->row[i]; h0 < r->row[i + 1]; h0++) {
          int j = r->col[h0];
          sum += R[i * m + j] * d[j];
        }
      if (!k) {
        q[h] -= sum;
        z[a] -= sum;
      } else
        z[n + u] -= sum;
    }
  }
  for (int i = 0; i < s; i++)
    for (int j = 0; j < s; j++)
      v[i] += r->es[i * s + j] * q[j];
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      w[i] += r->atom[i * n + j] * z[j];
  aes_kernel = r->gk;
  double e = aes(g, z, z + n, z + 4 * n, w, w + n, w + 4 * n);
  aes_kernel = NULL;
  if (!isfinite(e))
    return 1;
  for (int i = 0; i < m; i++)
    for (int j = 0; j < m; j++) {
      int u = i * m + j;
      b[u] = r->a[u] * t[j * m + i];
      x[u] = r->b[u] * R[u];
      F[u] = r->b[u] * y[u];
    }
  const double *T = r->ps, *Y = r->sps;
  for (int a = 0; a < n; a++)
    for (int i = r->first[a]; i < r->first[a + 1]; i++) {
      int h = g->shell[i], li = SHELL(g, h).l, ii = i * m + i;
      double ki = ex_kq[li];
      for (int j = r->first[a]; j < r->first[a + 1]; j++) {
        int k = g->shell[j], lj = SHELL(g, k).l, u = i * m + j, o = j * m + i,
            jj = j * m + j;
        double kj = ex_kq[lj], c = -EX_FRSCALE_ONSITE *
                                   ONECX[g->z[a] - 1][ex_spin_index(li, lj)] /
                                   16;
        double lam = c * (1 - .5 * (ki * r->q[h] + kj * r->q[k])),
               dl = -.5 * c * (ki * q[h] + kj * q[k]);
        double f = (h == k && li) ? -2 * c / (2 * li + 1) : 0,
               rr = f * (1 - ki * r->q[h]), dr = -f * ki * q[h];
        b[u] += rr * t[o] + dr * T[o] + lam * t[u] + dl * T[u];
        b[ii] += lam * t[jj] + dl * T[jj];
        x[u] += (rr + lam) * R[u] + (dr + dl) * P[u];
        x[ii] += lam * R[jj] + dl * P[jj];
        F[u] += (rr + lam) * y[u] + (dr + dl) * Y[u];
        F[ii] += lam * y[jj] + dl * Y[jj];
        double dy = R[u] * Y[u] + P[u] * y[u],
               dv = -.5 * c *
                    (dy + 2 * T[u] * t[u] + R[ii] * Y[jj] + P[ii] * y[jj] +
                     t[ii] * T[jj] + T[ii] * t[jj]);
        v[h] += ki * (dv - f * (dy + t[u] * T[o] + T[u] * t[o]));
        v[k] += kj * dv;
      }
    }

 }
 flip_panel(m,nr,X0,T0);
 wide(m,nr,0,T0,g->S,Z0);
 for(int h=0;h<nr;h++)for(int i=0;i<m;i++)for(int j=0;j<m;j++)
 B0[h*l+i*m+j]+=.5*Z0[h*l+j*m+i];
 wide(m,nr,0,B0,g->S,Z0);
 for(int lane=0;lane<nr;lane++){
 double *F=dst+lane*l,*tmp=Z0+lane*l,*v=V0+lane*(2*s+20*n),*w=v+2*s+10*n;
  for (int i = 0; i < m; i++) {
    int h = g->shell[i], a = g->atom[h];
    for (int j = 0; j < m; j++) {
      int u = i * m + j;
      tmp[u] -= .5 * (v[h] + w[a]) * g->S[u];
    }
    for (int k = 0; k < 9; k++) {
      const double *D = (k < 3 ? g->D + k * l : g->Q + (k - 3) * l) + i * m;
      double c = .5 * (k < 3 ? w[n + 3 * a + k] : w[4 * n + 6 * a + k - 3]);
      if (r->row[i + 1] - r->row[i] == m) {
        for (int j = 0; j < m; j++)
          tmp[i * m + j] -= c * D[j];
      } else
        for (int h0 = r->row[i]; h0 < r->row[i + 1]; h0++) {
          int j = r->col[h0];
          tmp[i * m + j] -= c * D[j];
        }
    }
  }
  for (int i = 0; i < m; i++)
    for (int j = 0; j < m; j++)
      F[i * m + j] += tmp[i * m + j] + tmp[j * m + i];
  }
  return 0;
}

int kernel(const G*g,const double*P,const double*R,double*F){
 return panel_kernel(g,P,R,F,1);
}
