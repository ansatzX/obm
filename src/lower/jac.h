// SPDX-License-Identifier: LGPL-3.0-or-later
#include "gx.h"
#include <complex.h>
#include <float.h>
#include "d4.inc"
typedef double complex Dual;
static inline Dual mulD(Dual a,Dual b){return creal(a)*creal(b)+I*(creal(a)*cimag(b)+cimag(a)*creal(b));}
static inline Dual divD(Dual a,Dual b){double r=creal(a)/creal(b);return r+I*((cimag(a)-r*cimag(b))/creal(b));}
static inline Dual sqrtD(Dual a){double r=sqrt(creal(a));return r+I*(cimag(a)==0?0:cimag(a)/(2*r));}
static inline Dual expD(Dual a){double r=exp(creal(a));return r+I*(r*cimag(a));}
static inline Dual erfD(Dual a){double x=creal(a);return erf(x)+I*(2/sqrt(PI)*exp(-x*x)*cimag(a));}
static inline Dual tanhD(Dual a){double r=tanh(creal(a));return r+I*((1-r*r)*cimag(a));}
static inline Dual fabsD(Dual a){return creal(a)<0?-a:a;}
static inline Dual powD(Dual a,Dual b){
 double x=creal(a),y=creal(b),r=pow(x,y);
 return r+I*((cimag(a)==0?0:y*pow(x,y-1)*cimag(a))+(cimag(b)==0?0:r*log(x)*cimag(b)));}
#define isfiniteD(a) isfinite(creal(a))

inline static Dual distdual(const Dual *x, int i, int j)
{
  Dual r = 0;
  for (int k = 0; (creal(k) < creal(3)); k++)
  {
    Dual d = x[(_Generic((3 * i),Dual:mulD(3,i),default:(3 * i))) + k] - x[(_Generic((3 * j),Dual:mulD(3,j),default:(3 * j))) + k];
    r += _Generic((d * d),Dual:mulD(d,d),default:(d * d));
  }

  return sqrtD(r);
}

;
typedef struct
{
  int n;
  int m;
  int s;
  const int *z;
  const Dual *x;
  int *atom;
  int *loc;
  int *ao;
  int *shell;
  Dual *q;
  Dual *cn;
  Dual *bc;
  Dual *co;
  Dual *hc;
  Dual *S;
  Dual *D;
  Dual *Q;
  Dual *H;
} Gdual;
static _Thread_local Dual *bx;
static _Thread_local Dual *bcn;
static _Thread_local Dual *bs;
static void radial(const Gdual *g, int i, int j, Dual dr)
{
  if (i == j)
    return;
  Dual r = distdual(g->x, i, j);
  for (int k = 0; (creal(k) < creal(3)); k++)
  {
    Dual t = _Generic(((dr * (g->x[(3 * i) + k] - g->x[(3 * j) + k])) / r),Dual:divD(_Generic((dr * (g->x[(3 * i) + k] - g->x[(3 * j) + k])),Dual:mulD(dr,g->x[(_Generic((3 * i),Dual:mulD(3,i),default:(3 * i))) + k] - g->x[(_Generic((3 * j),Dual:mulD(3,j),default:(3 * j))) + k]),default:(dr * (g->x[(3 * i) + k] - g->x[(3 * j) + k]))),r),default:((dr * (g->x[(3 * i) + k] - g->x[(3 * j) + k])) / r));
    bx[(_Generic((3 * i),Dual:mulD(3,i),default:(3 * i))) + k] += t;
    bx[(_Generic((3 * j),Dual:mulD(3,j),default:(3 * j))) + k] -= t;
  }

}

;
static Dual ex_general_average(Dual x, Dual y, Dual xi)
{
  if ((x == 0.0) || (y == 0.0))
    return 0.0;
  return _Generic((powD(x * y, xi * 0.5) * powD(2.0 / (x + y), xi - 1.0)),Dual:mulD(powD(_Generic((x * y),Dual:mulD(x,y),default:(x * y)), _Generic((xi * 0.5),Dual:mulD(xi,0.5),default:(xi * 0.5))),powD(_Generic((2.0 / (x + y)),Dual:divD(2.0,x + y),default:(2.0 / (x + y))), xi - 1.0)),default:(powD(x * y, xi * 0.5) * powD(2.0 / (x + y), xi - 1.0)));
}

;
static void jmul(int, const Dual *, const Dual *, Dual *);
static int ex_spin_index(int la, int lb)
{
  static const int indx[16] = {1, 2, 3, 4, 2, 5, 6, 7, 3, 6, 8, 9, 4, 7, 9, 10};
  return indx[(_Generic((la * 4),Dual:mulD(la,4),default:(la * 4))) + lb] - 1;
}

;
static Dual ex_rbar(const Gdual *g, int ia, int ib)
{
  int za = g->z[ia];
  int zb = g->z[ib];
  Dual sa = elem[za].rvdw_scale;
  Dual sb = elem[zb].rvdw_scale;
  return _Generic(((0.5 * (sa + sb)) * (vd(za, zb) * 1.8897261246204404)),Dual:mulD(_Generic((0.5 * (sa + sb)),Dual:mulD(0.5,sa + sb),default:(0.5 * (sa + sb))),_Generic((vd(za, zb) * 1.8897261246204404),Dual:mulD(vd(za, zb),1.8897261246204404),default:(vd(za, zb) * 1.8897261246204404))),default:((0.5 * (sa + sb)) * (vd(za, zb) * 1.8897261246204404)));
}

;
static Dual ex_r0(const Gdual *g, int ia, int ib)
{
  return _Generic((ex_rbar(g, ia, ib) * 1.8897261246204404),Dual:mulD(ex_rbar(g, ia, ib),1.8897261246204404),default:(ex_rbar(g, ia, ib) * 1.8897261246204404));
}

;
static Dual ex_mfx_kernel(Dual r, Dual kap, Dual etag)
{
  Dual rp = (EX_GEXP == 1.0) ? (r) : (powD(r, EX_GEXP));
  Dual num = EX_FRSCALE + (_Generic((EX_LRSCALE * erfD(EX_OMEGA * r)),Dual:mulD(EX_LRSCALE,erfD(_Generic((EX_OMEGA * r),Dual:mulD(EX_OMEGA,r),default:(EX_OMEGA * r)))),default:(EX_LRSCALE * erfD(EX_OMEGA * r))));
  Dual damp = expD(_Generic(((-kap) * rp),Dual:mulD(-kap,rp),default:((-kap) * rp)));
  Dual den = r + (_Generic((damp / etag),Dual:divD(damp,etag),default:(damp / etag)));
  return _Generic((num / den),Dual:divD(num,den),default:(num / den));
}

;
static void *ex_alloc(size_t count, size_t size)
{
  if (count == 0)
    count = 1;
  return calloc(count, size);
}

;
Dual exchangedual(const Gdual *g, const Dual *P, const Dual *qs, Dual *F, Dual *vs)
{
  if (((((!g) || (!P)) || (!qs)) || (!F)) || (!vs))
    return 0.0;
  int nao = g->m;
  int nsh = g->s;
  int nat = g->n;
  if (((((((creal(nao) <= creal(0))) || ((creal(nsh) <= creal(0)))) || ((creal(nat) <= creal(0)))) || (!g->S)) || (!g->x)) || (!g->z))
    return 0.0;
  size_t nn = _Generic((((size_t) nao) * ((size_t) nao)),Dual:mulD((size_t) nao,(size_t) nao),default:(((size_t) nao) * ((size_t) nao)));
  size_t nss = _Generic((((size_t) nsh) * ((size_t) nsh)),Dual:mulD((size_t) nsh,(size_t) nsh),default:(((size_t) nsh) * ((size_t) nsh)));
  size_t nat2 = _Generic((((size_t) nat) * ((size_t) nat)),Dual:mulD((size_t) nat,(size_t) nat),default:(((size_t) nat) * ((size_t) nat)));
  int *lsh = NULL;
  int *ao_shell = NULL;
  int *ao_atom = NULL;
  int *ao_l = NULL;
  int *atom_start = NULL;
  int *atom_end = NULL;
  Dual *gx_sh = NULL;
  Dual *kbo = NULL;
  Dual *gx = NULL;
  Dual *lam0 = NULL;
  Dual *kq = NULL;
  Dual *k1 = NULL;
  Dual *f = NULL;
  Dual *rcoef = NULL;
  Dual *ps = NULL;
  Dual *sps = NULL;
  Dual *b = NULL;
  Dual *x = NULL;
  Dual *tmp = NULL;
  Dual *v = NULL;
  Dual *y2 = NULL;
  Dual *y3 = NULL;
  Dual *dlam = NULL;
  Dual *dr = NULL;
  Dual energy = 0.0;
  int ok = 0;
  lsh = (int *) malloc(_Generic((((size_t) nsh) * (sizeof(int))),Dual:mulD((size_t) nsh,sizeof(int)),default:(((size_t) nsh) * (sizeof(int)))));
  ao_shell = (int *) malloc(_Generic((((size_t) nao) * (sizeof(int))),Dual:mulD((size_t) nao,sizeof(int)),default:(((size_t) nao) * (sizeof(int)))));
  ao_atom = (int *) malloc(_Generic((((size_t) nao) * (sizeof(int))),Dual:mulD((size_t) nao,sizeof(int)),default:(((size_t) nao) * (sizeof(int)))));
  ao_l = (int *) malloc(_Generic((((size_t) nao) * (sizeof(int))),Dual:mulD((size_t) nao,sizeof(int)),default:(((size_t) nao) * (sizeof(int)))));
  atom_start = (int *) malloc(_Generic((((size_t) nat) * (sizeof(int))),Dual:mulD((size_t) nat,sizeof(int)),default:(((size_t) nat) * (sizeof(int)))));
  atom_end = (int *) malloc(_Generic((((size_t) nat) * (sizeof(int))),Dual:mulD((size_t) nat,sizeof(int)),default:(((size_t) nat) * (sizeof(int)))));
  gx_sh = (Dual *) ex_alloc(nss, sizeof(Dual));
  kbo = (Dual *) ex_alloc(nat2, sizeof(Dual));
  gx = (Dual *) ex_alloc(nn, sizeof(Dual));
  lam0 = (Dual *) ex_alloc(nn, sizeof(Dual));
  kq = (Dual *) ex_alloc((size_t) nao, sizeof(Dual));
  k1 = (Dual *) ex_alloc(nn, sizeof(Dual));
  f = (Dual *) ex_alloc((size_t) nao, sizeof(Dual));
  rcoef = (Dual *) ex_alloc((size_t) nao, sizeof(Dual));
  ps = (Dual *) ex_alloc(nn, sizeof(Dual));
  sps = (Dual *) ex_alloc(nn, sizeof(Dual));
  b = (Dual *) ex_alloc(nn, sizeof(Dual));
  x = (Dual *) ex_alloc(nn, sizeof(Dual));
  tmp = (Dual *) ex_alloc(nn, sizeof(Dual));
  v = (Dual *) ex_alloc((size_t) nsh, sizeof(Dual));
  y2 = (Dual *) ex_alloc((size_t) nao, sizeof(Dual));
  y3 = (Dual *) ex_alloc((size_t) nao, sizeof(Dual));
  if ((((((((((((((((((((((!lsh) || (!ao_shell)) || (!ao_atom)) || (!ao_l)) || (!atom_start)) || (!atom_end)) || (!gx_sh)) || (!kbo)) || (!gx)) || (!lam0)) || (!kq)) || (!k1)) || (!f)) || (!rcoef)) || (!ps)) || (!sps)) || (!b)) || (!x)) || (!tmp)) || (!v)) || (!y2)) || (!y3))
    goto done;
  for (int i = 0; (creal(i) < creal(nao)); ++i)
    ao_shell[i] = -1;

  for (int a = 0; (creal(a) < creal(nat)); ++a)
  {
    atom_start[a] = -1;
    atom_end[a] = -1;
  }

  for (int t = 0; (creal(t) < creal(nsh)); ++t)
  {
    int a0 = g->ao[t];
    int a1 = ((creal(t + 1) < creal(nsh))) ? (g->ao[t + 1]) : (nao);
    int ia = g->atom[t];
    if (((((((!g->z) || ((creal(ia) < creal(0)))) || ((creal(ia) >= creal(nat)))) || ((creal(a0) < creal(0)))) || ((creal(a0) > creal(nao)))) || ((creal(a1) < creal(a0)))) || ((creal(a1) > creal(nao))))
      goto done;
    int l = elem[g->z[g->atom[t]]].sh[g->loc[t]].l;
    if (((creal(l) < creal(0))) || ((creal(l) > creal(3))))
      goto done;
    lsh[t] = l;
    for (int i = a0; (creal(i) < creal(a1)); ++i)
    {
      ao_shell[i] = t;
      ao_atom[i] = ia;
      ao_l[i] = l;
    }

  }

  for (int i = 0; (creal(i) < creal(nao)); ++i)
  {
    if ((creal(ao_shell[i]) < creal(0)))
      goto done;
    int ia = ao_atom[i];
    if ((creal(atom_start[ia]) < creal(0)))
      atom_start[ia] = i;
    atom_end[ia] = i + 1;
  }

  int maxblock = 1;
  for (int a = 0; (creal(a) < creal(nat)); ++a)
  {
    if ((creal(atom_start[a]) >= creal(0)))
    {
      int sz = atom_end[a] - atom_start[a];
      if ((creal(sz) > creal(maxblock)))
        maxblock = sz;
    }
  }

  dlam = (Dual *) ex_alloc(_Generic((((size_t) maxblock) * ((size_t) maxblock)),Dual:mulD((size_t) maxblock,(size_t) maxblock),default:(((size_t) maxblock) * ((size_t) maxblock))), sizeof(Dual));
  dr = (Dual *) ex_alloc((size_t) maxblock, sizeof(Dual));
  if ((!dlam) || (!dr))
    goto done;
  for (int i = 0; (creal(i) < creal(nsh)); ++i)
  {
    int ia = g->atom[i];
    int za = g->z[ia];
    int li = lsh[i];
    int ish = g->loc[i];
    Dual ui = _Generic((elem[za].sh[ish].lgam_fx * elem[za].gam),Dual:mulD(elem[za].sh[ish].lgam_fx,elem[za].gam),default:(elem[za].sh[ish].lgam_fx * elem[za].gam));
    Dual xii = elem[za].sh[ish].avg_exp_fx;
    Dual gi = ex_offdiag[li];
    for (int j = i; (creal(j) < creal(nsh)); ++j)
    {
      int ja = g->atom[j];
      int zb = g->z[ja];
      int lj = lsh[j];
      int jsh = g->loc[j];
      Dual uj = _Generic((elem[zb].sh[jsh].lgam_fx * elem[zb].gam),Dual:mulD(elem[zb].sh[jsh].lgam_fx,elem[zb].gam),default:(elem[zb].sh[jsh].lgam_fx * elem[zb].gam));
      Dual xij = elem[zb].sh[jsh].avg_exp_fx;
      Dual gj = ex_offdiag[lj];
      Dual xi = ((creal(xii) > creal(xij))) ? (xii) : (xij);
      Dual eta = ex_general_average(ui, uj, xi);
      Dual gfac = (i == j) ? (EX_ONDIAG) : (sqrtD(_Generic((gi * gj),Dual:mulD(gi,gj),default:(gi * gj))));
      Dual r = (ia == ja) ? (0.0) : (distdual(g->x, ia, ja));
      Dual kap = 0.0;
      if (ia != ja)
        kap = (EX_HUBBARD_EXP) + (_Generic((EX_HUBBARD_EXP_R0 * ex_r0(g, ia, ja)),Dual:mulD(EX_HUBBARD_EXP_R0,ex_r0(g, ia, ja)),default:(EX_HUBBARD_EXP_R0 * ex_r0(g, ia, ja))));
      Dual val = ex_mfx_kernel(r, kap, _Generic((eta * gfac),Dual:mulD(eta,gfac),default:(eta * gfac)));
      gx_sh[(_Generic((((size_t) i) * nsh),Dual:mulD((size_t) i,nsh),default:(((size_t) i) * nsh))) + j] = val;
      gx_sh[(_Generic((((size_t) j) * nsh),Dual:mulD((size_t) j,nsh),default:(((size_t) j) * nsh))) + i] = val;
    }

  }

  for (int i = 0; (creal(i) < creal(nat)); ++i)
  {
    int zi = g->z[i];
    Dual ci = fabsD(elem[zi].cscale);
    Dual ri = elem[zi].crad;
    for (int j = 0; (creal(j) < creal(i)); ++j)
    {
      int zj = g->z[j];
      Dual cj = fabsD(elem[zj].cscale);
      Dual rj = elem[zj].crad;
      Dual cbar = _Generic((0.5 * (ci + cj)),Dual:mulD(0.5,ci + cj),default:(0.5 * (ci + cj)));
      Dual rbar = sqrtD(_Generic((ri * rj),Dual:mulD(ri,rj),default:(ri * rj)));
      Dual r0 = ex_r0(g, i, j);
      Dual r = distdual(g->x, i, j);
      Dual arg = _Generic((((-(r - rbar)) * 1.8897261246204404) / r0),Dual:divD(_Generic(((-(r - rbar)) * 1.8897261246204404),Dual:mulD(-(r - rbar),1.8897261246204404),default:((-(r - rbar)) * 1.8897261246204404)),r0),default:(((-(r - rbar)) * 1.8897261246204404) / r0));
      Dual val = _Generic((((-cbar) * 0.5) * (1.0 + erfD(arg))),Dual:mulD(_Generic(((-cbar) * 0.5),Dual:mulD(-cbar,0.5),default:((-cbar) * 0.5)),1.0 + erfD(arg)),default:(((-cbar) * 0.5) * (1.0 + erfD(arg))));
      kbo[(_Generic((((size_t) i) * nat),Dual:mulD((size_t) i,nat),default:(((size_t) i) * nat))) + j] = val;
      kbo[(_Generic((((size_t) j) * nat),Dual:mulD((size_t) j,nat),default:(((size_t) j) * nat))) + i] = val;
    }

  }

  for (int m = 0; (creal(m) < creal(nao)); ++m)
  {
    int sm = ao_shell[m];
    int am = ao_atom[m];
    int lm = ao_l[m];
    int za = g->z[am];
    kq[m] = ex_kq[lm];
    for (int k = 0; (creal(k) < creal(nao)); ++k)
    {
      size_t mk = (_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + k;
      int sk = ao_shell[k];
      int ak = ao_atom[k];
      int lk = ao_l[k];
      Dual gv = gx_sh[(_Generic((((size_t) sm) * nsh),Dual:mulD((size_t) sm,nsh),default:(((size_t) sm) * nsh))) + sk];
      Dual kv = kbo[(_Generic((((size_t) am) * nat),Dual:mulD((size_t) am,nat),default:(((size_t) am) * nat))) + ak];
      gx[mk] = gv;
      k1[mk] = (_Generic(((-0.125) * gv),Dual:mulD(-0.125,gv),default:((-0.125) * gv))) + (_Generic((0.5 * kv),Dual:mulD(0.5,kv),default:(0.5 * kv)));
      if (am == ak)
        lam0[mk] = _Generic((EX_FRSCALE_ONSITE * ONECX[za - 1][ex_spin_index(lm, lk)]),Dual:mulD(EX_FRSCALE_ONSITE,ONECX[za - 1][ex_spin_index(lm, lk)]),default:(EX_FRSCALE_ONSITE * ONECX[za - 1][ex_spin_index(lm, lk)]));
      else
        lam0[mk] = 0.0;
    }

  }

  for (int m = 0; (creal(m) < creal(nao)); ++m)
  {
    f[m] = _Generic((kq[m] * qs[ao_shell[m]]),Dual:mulD(kq[m],qs[ao_shell[m]]),default:(kq[m] * qs[ao_shell[m]]));
  }

  for (int m = 0; (creal(m) < creal(nao)); ++m)
  {
    int l = ao_l[m];
    if ((creal(l) >= creal(1)))
      rcoef[m] = _Generic(((lam0[(((size_t) m) * nao) + m] * (1.0 - f[m])) / (2.0 * ((2 * l) + 1))),Dual:divD(_Generic((lam0[(((size_t) m) * nao) + m] * (1.0 - f[m])),Dual:mulD(lam0[(_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + m],1.0 - f[m]),default:(lam0[(((size_t) m) * nao) + m] * (1.0 - f[m]))),_Generic((2.0 * ((2 * l) + 1)),Dual:mulD(2.0,(_Generic((2 * l),Dual:mulD(2,l),default:(2 * l))) + 1),default:(2.0 * ((2 * l) + 1)))),default:((lam0[(((size_t) m) * nao) + m] * (1.0 - f[m])) / (2.0 * ((2 * l) + 1))));
    else
      rcoef[m] = 0.0;
  }

  jmul(nao, P, g->S, ps);
  jmul(nao, g->S, ps, sps);
  energy = 0.0;
  for (int m = 0; (creal(m) < creal(nao)); ++m)
  {
    for (int k = 0; (creal(k) < creal(nao)); ++k)
    {
      size_t mk = (_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + k;
      size_t km = (_Generic((((size_t) k) * nao),Dual:mulD((size_t) k,nao),default:(((size_t) k) * nao))) + m;
      Dual a1 = k1[mk];
      Dual a2 = _Generic(((-0.125) * gx[mk]),Dual:mulD(-0.125,gx[mk]),default:((-0.125) * gx[mk]));
      Dual pkm = ps[km];
      Dual t1 = _Generic((ps[mk] * pkm),Dual:mulD(ps[mk],pkm),default:(ps[mk] * pkm));
      Dual t2 = _Generic((P[mk] * sps[mk]),Dual:mulD(P[mk],sps[mk]),default:(P[mk] * sps[mk]));
      energy += (_Generic((a1 * t1),Dual:mulD(a1,t1),default:(a1 * t1))) + (_Generic((a2 * t2),Dual:mulD(a2,t2),default:(a2 * t2)));
      b[mk] = _Generic((a1 * pkm),Dual:mulD(a1,pkm),default:(a1 * pkm));
      x[mk] = _Generic((a2 * P[mk]),Dual:mulD(a2,P[mk]),default:(a2 * P[mk]));
    }

  }

  for (int a = 0; (creal(a) < creal(nat)); ++a)
  {
    int i0 = atom_start[a];
    int i1 = atom_end[a];
    if ((creal(i0) < creal(0)))
      continue;
    int na = i1 - i0;
    memset(dlam, 0, _Generic(((((size_t) na) * ((size_t) na)) * (sizeof(Dual))),Dual:mulD(_Generic((((size_t) na) * ((size_t) na)),Dual:mulD((size_t) na,(size_t) na),default:(((size_t) na) * ((size_t) na))),sizeof(Dual)),default:((((size_t) na) * ((size_t) na)) * (sizeof(Dual)))));
    memset(dr, 0, _Generic((((size_t) na) * (sizeof(Dual))),Dual:mulD((size_t) na,sizeof(Dual)),default:(((size_t) na) * (sizeof(Dual)))));
    for (int mm = 0; (creal(mm) < creal(na)); ++mm)
    {
      int m = i0 + mm;
      int sm = ao_shell[m];
      size_t mmidx = (_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + m;
      Dual dpm = P[mmidx];
      Dual dspm = ps[mmidx];
      Dual y1m = 0.0;
      Dual y2m = 0.0;
      Dual y3m = 0.0;
      for (int kk = 0; (creal(kk) < creal(na)); ++kk)
      {
        int k = i0 + kk;
        size_t mk = (_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + k;
        size_t kkidx = (_Generic((((size_t) k) * nao),Dual:mulD((size_t) k,nao),default:(((size_t) k) * nao))) + k;
        Dual l0 = lam0[mk];
        Dual lam = (l0 != 0.0) ? (_Generic((l0 * (1.0 - (0.5 * (f[m] + f[k])))),Dual:mulD(l0,1.0 - (_Generic((0.5 * (f[m] + f[k])),Dual:mulD(0.5,f[m] + f[k]),default:(0.5 * (f[m] + f[k]))))),default:(l0 * (1.0 - (0.5 * (f[m] + f[k])))))) : (0.0);
        int same = ao_shell[k] == sm;
        Dual rr = (same) ? (_Generic((0.25 * rcoef[m]),Dual:mulD(0.25,rcoef[m]),default:(0.25 * rcoef[m]))) : (0.0);
        Dual pkm = ps[(_Generic((((size_t) k) * nao),Dual:mulD((size_t) k,nao),default:(((size_t) k) * nao))) + m];
        Dual t1 = _Generic((ps[mk] * pkm),Dual:mulD(ps[mk],pkm),default:(ps[mk] * pkm));
        Dual t2 = _Generic((P[mk] * sps[mk]),Dual:mulD(P[mk],sps[mk]),default:(P[mk] * sps[mk]));
        Dual t3 = _Generic((ps[mk] * ps[mk]),Dual:mulD(ps[mk],ps[mk]),default:(ps[mk] * ps[mk]));
        Dual a3 = _Generic(((-lam) / 16.0),Dual:divD(-lam,16.0),default:((-lam) / 16.0));
        Dual a2 = rr + a3;
        energy += ((_Generic((rr * t1),Dual:mulD(rr,t1),default:(rr * t1))) + (_Generic((a2 * t2),Dual:mulD(a2,t2),default:(a2 * t2)))) + (_Generic((a3 * t3),Dual:mulD(a3,t3),default:(a3 * t3)));
        b[mk] += (_Generic((rr * pkm),Dual:mulD(rr,pkm),default:(rr * pkm))) + (_Generic((a3 * ps[mk]),Dual:mulD(a3,ps[mk]),default:(a3 * ps[mk])));
        x[mk] += _Generic((a2 * P[mk]),Dual:mulD(a2,P[mk]),default:(a2 * P[mk]));
        if (l0 != 0.0)
        {
          y1m += _Generic((lam * P[kkidx]),Dual:mulD(lam,P[kkidx]),default:(lam * P[kkidx]));
          y2m += _Generic((lam * ps[kkidx]),Dual:mulD(lam,ps[kkidx]),default:(lam * ps[kkidx]));
          y3m += _Generic((lam * sps[kkidx]),Dual:mulD(lam,sps[kkidx]),default:(lam * sps[kkidx]));
          dlam[(_Generic((((size_t) mm) * na),Dual:mulD((size_t) mm,na),default:(((size_t) mm) * na))) + kk] = _Generic(((-(((t2 + t3) + (dpm * sps[kkidx])) + (dspm * ps[kkidx]))) / 16.0),Dual:divD(-(((t2 + t3) + (_Generic((dpm * sps[kkidx]),Dual:mulD(dpm,sps[kkidx]),default:(dpm * sps[kkidx])))) + (_Generic((dspm * ps[kkidx]),Dual:mulD(dspm,ps[kkidx]),default:(dspm * ps[kkidx])))),16.0),default:((-(((t2 + t3) + (dpm * sps[kkidx])) + (dspm * ps[kkidx]))) / 16.0));
        }
        if (same)
          dr[mm] += _Generic((0.25 * (t1 + t2)),Dual:mulD(0.25,t1 + t2),default:(0.25 * (t1 + t2)));
      }

      energy -= _Generic((((dpm * y3m) + (dspm * y2m)) / 16.0),Dual:divD((_Generic((dpm * y3m),Dual:mulD(dpm,y3m),default:(dpm * y3m))) + (_Generic((dspm * y2m),Dual:mulD(dspm,y2m),default:(dspm * y2m))),16.0),default:(((dpm * y3m) + (dspm * y2m)) / 16.0));
      x[mmidx] -= _Generic((y1m / 16.0),Dual:divD(y1m,16.0),default:(y1m / 16.0));
      y2[m] = y2m;
      y3[m] = y3m;
    }

    for (int mm = 0; (creal(mm) < creal(na)); ++mm)
    {
      int m = i0 + mm;
      int sm = ao_shell[m];
      for (int kk = 0; (creal(kk) < creal(na)); ++kk)
      {
        int k = i0 + kk;
        size_t mk = (_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + k;
        Dual l0 = lam0[mk];
        if (l0 != 0.0)
        {
          Dual dl_mk = dlam[(_Generic((((size_t) mm) * na),Dual:mulD((size_t) mm,na),default:(((size_t) mm) * na))) + kk];
          Dual dl_km = dlam[(_Generic((((size_t) kk) * na),Dual:mulD((size_t) kk,na),default:(((size_t) kk) * na))) + mm];
          v[sm] -= _Generic((((0.5 * l0) * kq[m]) * (dl_mk + dl_km)),Dual:mulD(_Generic(((0.5 * l0) * kq[m]),Dual:mulD(_Generic((0.5 * l0),Dual:mulD(0.5,l0),default:(0.5 * l0)),kq[m]),default:((0.5 * l0) * kq[m])),dl_mk + dl_km),default:(((0.5 * l0) * kq[m]) * (dl_mk + dl_km)));
        }
      }

      int l = ao_l[m];
      if ((creal(l) >= creal(1)))
      {
        v[sm] -= _Generic((((dr[mm] * lam0[(((size_t) m) * nao) + m]) * kq[m]) / (2.0 * ((2 * l) + 1))),Dual:divD(_Generic(((dr[mm] * lam0[(((size_t) m) * nao) + m]) * kq[m]),Dual:mulD(_Generic((dr[mm] * lam0[(((size_t) m) * nao) + m]),Dual:mulD(dr[mm],lam0[(_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + m]),default:(dr[mm] * lam0[(((size_t) m) * nao) + m])),kq[m]),default:((dr[mm] * lam0[(((size_t) m) * nao) + m]) * kq[m])),_Generic((2.0 * ((2 * l) + 1)),Dual:mulD(2.0,(_Generic((2 * l),Dual:mulD(2,l),default:(2 * l))) + 1),default:(2.0 * ((2 * l) + 1)))),default:(((dr[mm] * lam0[(((size_t) m) * nao) + m]) * kq[m]) / (2.0 * ((2 * l) + 1))));
      }
    }

  }

  if (bx)
  {
    for (int i = 0; (creal(i) < creal(nsh)); i++)
      for (int j = 0; (creal(j) < creal(i)); j++)
    {
      int a = g->atom[i];
      int c = g->atom[j];
      if (a == c)
        continue;
      int za = g->z[a];
      int zc = g->z[c];
      const Sh *h = &elem[za].sh[g->loc[i]];
      const Sh *l = &elem[zc].sh[g->loc[j]];
      Dual xi = ((creal(h->avg_exp_fx) > creal(l->avg_exp_fx))) ? (h->avg_exp_fx) : (l->avg_exp_fx);
      Dual eta = _Generic((ex_general_average(h->lgam_fx * elem[za].gam, l->lgam_fx * elem[zc].gam, xi) * sqrtD(ex_offdiag[h->l] * ex_offdiag[l->l])),Dual:mulD(ex_general_average(_Generic((h->lgam_fx * elem[za].gam),Dual:mulD(h->lgam_fx,elem[za].gam),default:(h->lgam_fx * elem[za].gam)), _Generic((l->lgam_fx * elem[zc].gam),Dual:mulD(l->lgam_fx,elem[zc].gam),default:(l->lgam_fx * elem[zc].gam)), xi),sqrtD(_Generic((ex_offdiag[h->l] * ex_offdiag[l->l]),Dual:mulD(ex_offdiag[h->l],ex_offdiag[l->l]),default:(ex_offdiag[h->l] * ex_offdiag[l->l])))),default:(ex_general_average(h->lgam_fx * elem[za].gam, l->lgam_fx * elem[zc].gam, xi) * sqrtD(ex_offdiag[h->l] * ex_offdiag[l->l])));
      Dual r = distdual(g->x, a, c);
      Dual r0 = ex_r0(g, a, c);
      Dual kap = (EX_HUBBARD_EXP) + (_Generic((EX_HUBBARD_EXP_R0 * r0),Dual:mulD(EX_HUBBARD_EXP_R0,r0),default:(EX_HUBBARD_EXP_R0 * r0)));
      Dual damp = divD(expD(mulD(-kap, EX_GEXP==1 ? r : powD(r,EX_GEXP))),eta);
      Dual slope = EX_GEXP==1 ? kap : mulD(kap*EX_GEXP,powD(r,EX_GEXP-1));
      Dual dg = divD(mulD(2*EX_LRSCALE*EX_OMEGA/1.772453850905516,
                          expD(mulD(mulD(-EX_OMEGA*EX_OMEGA,r),r))) -
                     mulD(gx_sh[i*nsh+j],1-mulD(slope,damp)),r+damp);
      Dual arg = _Generic((((-(r - sqrtD(elem[za].crad * elem[zc].crad))) * 1.8897261246204404) / r0),Dual:divD(_Generic(((-(r - sqrtD(elem[za].crad * elem[zc].crad))) * 1.8897261246204404),Dual:mulD(-(r - sqrtD(_Generic((elem[za].crad * elem[zc].crad),Dual:mulD(elem[za].crad,elem[zc].crad),default:(elem[za].crad * elem[zc].crad)))),1.8897261246204404),default:((-(r - sqrtD(elem[za].crad * elem[zc].crad))) * 1.8897261246204404)),r0),default:(((-(r - sqrtD(elem[za].crad * elem[zc].crad))) * 1.8897261246204404) / r0));
      Dual dk = _Generic((((((.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale))) * 1.8897261246204404) / r0) / 1.772453850905516) * expD((-arg) * arg)),Dual:mulD(_Generic(((((.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale))) * 1.8897261246204404) / r0) / 1.772453850905516),Dual:divD(_Generic((((.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale))) * 1.8897261246204404) / r0),Dual:divD(_Generic(((.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale))) * 1.8897261246204404),Dual:mulD(_Generic((.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale))),Dual:mulD(.5,fabsD(elem[za].cscale) + fabsD(elem[zc].cscale)),default:(.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale)))),1.8897261246204404),default:((.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale))) * 1.8897261246204404)),r0),default:(((.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale))) * 1.8897261246204404) / r0)),1.772453850905516),default:((((.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale))) * 1.8897261246204404) / r0) / 1.772453850905516)),expD(_Generic(((-arg) * arg),Dual:mulD(-arg,arg),default:((-arg) * arg)))),default:(((((.5 * (fabsD(elem[za].cscale) + fabsD(elem[zc].cscale))) * 1.8897261246204404) / r0) / 1.772453850905516) * expD((-arg) * arg)));
      Dual bar = 0;
      for (int u = g->ao[i]; (creal(u) < creal(g->ao[i + 1])); u++)
        for (int v0 = g->ao[j]; (creal(v0) < creal(g->ao[j + 1])); v0++)
      {
        int h0 = (_Generic((u * nao),Dual:mulD(u,nao),default:(u * nao))) + v0;
        int h1 = (_Generic((v0 * nao),Dual:mulD(v0,nao),default:(v0 * nao))) + u;
        bar += (_Generic((((dk - (.25 * dg)) * ps[h0]) * ps[h1]),Dual:mulD(_Generic(((dk - (.25 * dg)) * ps[h0]),Dual:mulD(dk - (_Generic((.25 * dg),Dual:mulD(.25,dg),default:(.25 * dg))),ps[h0]),default:((dk - (.25 * dg)) * ps[h0])),ps[h1]),default:(((dk - (.25 * dg)) * ps[h0]) * ps[h1]))) - (_Generic((((.25 * dg) * P[h0]) * sps[h0]),Dual:mulD(_Generic(((.25 * dg) * P[h0]),Dual:mulD(_Generic((.25 * dg),Dual:mulD(.25,dg),default:(.25 * dg)),P[h0]),default:((.25 * dg) * P[h0])),sps[h0]),default:(((.25 * dg) * P[h0]) * sps[h0])));
      }


      radial(g, a, c, bar);
    }


    for (int i = 0; (creal(i) < creal(nao)); i++)
      for (int j = 0; (creal(j) < creal(nao)); j++)
      sps[(_Generic((i * nao),Dual:mulD(i,nao),default:(i * nao))) + j] = ps[(_Generic((j * nao),Dual:mulD(j,nao),default:(j * nao))) + i];


    jmul(nao, x, sps, tmp);
    for (size_t i = 0; (creal(i) < creal(nn)); i++)
      bs[i] += tmp[i];

    jmul(nao, g->S, x, tmp);
    for (size_t i = 0; (creal(i) < creal(nn)); i++)
      tmp[i] += _Generic((2 * b[i]),Dual:mulD(2,b[i]),default:(2 * b[i]));

    for (int i = 0; (creal(i) < creal(nao)); i++)
      tmp[(_Generic((i * nao),Dual:mulD(i,nao),default:(i * nao))) + i] -= _Generic((y2[i] / 8),Dual:divD(y2[i],8),default:(y2[i] / 8));

    jmul(nao, P, tmp, ps);
    for (size_t i = 0; (creal(i) < creal(nn)); i++)
      bs[i] += ps[i];

    for (int t = 0; (creal(t) < creal(nsh)); t++)
      vs[t] += v[t];

    ok = 1;
    goto done;
  }
  jmul(nao, g->S, x, tmp);
  for (size_t i = 0; (creal(i) < creal(nn)); ++i)
    b[i] += _Generic((0.5 * tmp[i]),Dual:mulD(0.5,tmp[i]),default:(0.5 * tmp[i]));

  jmul(nao, b, g->S, tmp);
  for (int m = 0; (creal(m) < creal(nao)); ++m)
  {
    for (int k = 0; (creal(k) < creal(nao)); ++k)
    {
      size_t mk = (_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + k;
      size_t km = (_Generic((((size_t) k) * nao),Dual:mulD((size_t) k,nao),default:(((size_t) k) * nao))) + m;
      x[mk] = ((tmp[mk] + tmp[km]) - (_Generic(((0.125 * gx[mk]) * sps[mk]),Dual:mulD(_Generic((0.125 * gx[mk]),Dual:mulD(0.125,gx[mk]),default:(0.125 * gx[mk])),sps[mk]),default:((0.125 * gx[mk]) * sps[mk])))) - (_Generic((((y2[m] + y2[k]) * g->S[mk]) / 16.0),Dual:divD(_Generic(((y2[m] + y2[k]) * g->S[mk]),Dual:mulD(y2[m] + y2[k],g->S[mk]),default:((y2[m] + y2[k]) * g->S[mk])),16.0),default:(((y2[m] + y2[k]) * g->S[mk]) / 16.0)));
    }

  }

  for (int a = 0; (creal(a) < creal(nat)); ++a)
  {
    int i0 = atom_start[a];
    int i1 = atom_end[a];
    if ((creal(i0) < creal(0)))
      continue;
    for (int m = i0; (creal(m) < creal(i1)); ++m)
    {
      int sm = ao_shell[m];
      for (int k = i0; (creal(k) < creal(i1)); ++k)
      {
        size_t mk = (_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + k;
        Dual l0 = lam0[mk];
        Dual lam = (l0 != 0.0) ? (_Generic((l0 * (1.0 - (0.5 * (f[m] + f[k])))),Dual:mulD(l0,1.0 - (_Generic((0.5 * (f[m] + f[k])),Dual:mulD(0.5,f[m] + f[k]),default:(0.5 * (f[m] + f[k]))))),default:(l0 * (1.0 - (0.5 * (f[m] + f[k])))))) : (0.0);
        Dual rr = (ao_shell[k] == sm) ? (_Generic((0.25 * rcoef[m]),Dual:mulD(0.25,rcoef[m]),default:(0.25 * rcoef[m]))) : (0.0);
        x[mk] += _Generic(((rr - (lam / 16.0)) * sps[mk]),Dual:mulD(rr - (_Generic((lam / 16.0),Dual:divD(lam,16.0),default:(lam / 16.0))),sps[mk]),default:((rr - (lam / 16.0)) * sps[mk]));
      }

      x[(_Generic((((size_t) m) * nao),Dual:mulD((size_t) m,nao),default:(((size_t) m) * nao))) + m] -= _Generic((y3[m] / 16.0),Dual:divD(y3[m],16.0),default:(y3[m] / 16.0));
    }

  }

  for (size_t i = 0; (creal(i) < creal(nn)); ++i)
    F[i] += x[i];

  for (int t = 0; (creal(t) < creal(nsh)); ++t)
    vs[t] += v[t];

  ok = 1;
  done:
  free(lsh);

  free(ao_shell);
  free(ao_atom);
  free(ao_l);
  free(atom_start);
  free(atom_end);
  free(gx_sh);
  free(kbo);
  free(gx);
  free(lam0);
  free(kq);
  free(k1);
  free(f);
  free(rcoef);
  free(ps);
  free(sps);
  free(b);
  free(x);
  free(tmp);
  free(v);
  free(y2);
  free(y3);
  free(dlam);
  free(dr);
  return (ok) ? (energy) : (NAN);
}

;
static const Dual SQRTPI = 1.772453850905516;
static const Dual AATOAA = 1.8897261246204404;
inline static Dual sqrt_cn(Dual cn)
{
  return sqrtD(cn + 1e-12) - 1e-6;
}

;
inline static Dual first_order_g(Dual q)
{
  Dual a = q - SPLIT_OFFSET;
  Dual b = q + SPLIT_OFFSET;
  return _Generic((0.5 * (2.0 + (SPLIT_SLOPE * (erfD(a) + erfD(b))))),Dual:mulD(0.5,2.0 + (_Generic((SPLIT_SLOPE * (erfD(a) + erfD(b))),Dual:mulD(SPLIT_SLOPE,erfD(a) + erfD(b)),default:(SPLIT_SLOPE * (erfD(a) + erfD(b)))))),default:(0.5 * (2.0 + (SPLIT_SLOPE * (erfD(a) + erfD(b))))));
}

;
inline static Dual first_order_g1(Dual q)
{
  Dual a = q - SPLIT_OFFSET;
  Dual b = q + SPLIT_OFFSET;
  return _Generic(((SPLIT_SLOPE * (expD((-a) * a) + expD((-b) * b))) / SQRTPI),Dual:divD(_Generic((SPLIT_SLOPE * (expD((-a) * a) + expD((-b) * b))),Dual:mulD(SPLIT_SLOPE,expD(_Generic(((-a) * a),Dual:mulD(-a,a),default:((-a) * a))) + expD(_Generic(((-b) * b),Dual:mulD(-b,b),default:((-b) * b)))),default:(SPLIT_SLOPE * (expD((-a) * a) + expD((-b) * b)))),SQRTPI),default:((SPLIT_SLOPE * (expD((-a) * a) + expD((-b) * b))) / SQRTPI));
}

;
inline static Dual rep_kpen(int z)
{
  return ((creal(z) <= creal(2))) ? (REP_K2LIGHT) : (REP_K2);
}

;
inline static Dual pair_rvdw(const Gdual *g, int i, int j)
{
  int za = g->z[i];
  int zb = g->z[j];
  Dual s = elem[za].rvdw_scale + elem[zb].rvdw_scale;
  return _Generic((((0.5 * s) * vd(za, zb)) * AATOAA),Dual:mulD(_Generic(((0.5 * s) * vd(za, zb)),Dual:mulD(_Generic((0.5 * s),Dual:mulD(0.5,s),default:(0.5 * s)),vd(za, zb)),default:((0.5 * s) * vd(za, zb))),AATOAA),default:(((0.5 * s) * vd(za, zb)) * AATOAA));
}

;
Dual electrodual(const Gdual *g, const Dual *qs, Dual *vs)
{
  if (((!g) || ((creal(g->n) <= creal(0)))) || ((creal(g->s) <= creal(0))))
    return 0.0;
  const int nat = g->n;
  const int nsh = g->s;
  const size_t nat_sz = (size_t) nat;
  const size_t nsh_sz = (size_t) nsh;
  const size_t total = ((_Generic((6 * nat_sz),Dual:mulD(6,nat_sz),default:(6 * nat_sz))) + (_Generic((9 * nsh_sz),Dual:mulD(9,nsh_sz),default:(9 * nsh_sz)))) + (_Generic(((2 * nsh_sz) * nsh_sz),Dual:mulD(_Generic((2 * nsh_sz),Dual:mulD(2,nsh_sz),default:(2 * nsh_sz)),nsh_sz),default:((2 * nsh_sz) * nsh_sz)));
  Dual *buf = calloc(total, sizeof(Dual));
  if (!buf)
    return NAN;
  Dual *ptr = buf;
  Dual *qa = ptr;
  ptr += nat_sz;
  Dual *fcn = ptr;
  ptr += nat_sz;
  Dual *gval = ptr;
  ptr += nat_sz;
  Dual *dgval = ptr;
  ptr += nat_sz;
  Dual *muq = ptr;
  ptr += nat_sz;
  Dual *vrep = ptr;
  ptr += nat_sz;
  Dual *mu = ptr;
  ptr += nsh_sz;
  Dual *uval = ptr;
  ptr += nsh_sz;
  Dual *refr = ptr;
  ptr += nsh_sz;
  Dual *gam3 = ptr;
  ptr += nsh_sz;
  Dual *gam4 = ptr;
  ptr += nsh_sz;
  Dual *gq = ptr;
  ptr += nsh_sz;
  Dual *gr = ptr;
  ptr += nsh_sz;
  Dual *tq = ptr;
  ptr += nsh_sz;
  Dual *w3 = ptr;
  ptr += nsh_sz;
  Dual *gamma = ptr;
  ptr += _Generic((nsh_sz * nsh_sz),Dual:mulD(nsh_sz,nsh_sz),default:(nsh_sz * nsh_sz));
  Dual *tau = ptr;
  for (int t = 0; (creal(t) < creal(nsh)); ++t)
    qa[g->atom[t]] += qs[t];

  for (int a = 0; (creal(a) < creal(nat)); ++a)
  {
    fcn[a] = sqrt_cn(g->cn[a]);
    Dual q = qa[a];
    gval[a] = first_order_g(q);
    dgval[a] = first_order_g1(q);
  }

  for (int t = 0; (creal(t) < creal(nsh)); ++t)
  {
    int a = g->atom[t];
    int z = g->z[a];
    const El *e = &elem[z];
    const Sh *sh = &e->sh[g->loc[t]];
    mu[t] = _Generic((sh->ipea * (1.0 + (e->ipea_cn * fcn[a]))),Dual:mulD(sh->ipea,1.0 + (_Generic((e->ipea_cn * fcn[a]),Dual:mulD(e->ipea_cn,fcn[a]),default:(e->ipea_cn * fcn[a])))),default:(sh->ipea * (1.0 + (e->ipea_cn * fcn[a]))));
    uval[t] = _Generic(((sh->lgam * e->gam) * (1.0 + (e->gam_cn * fcn[a]))),Dual:mulD(_Generic((sh->lgam * e->gam),Dual:mulD(sh->lgam,e->gam),default:(sh->lgam * e->gam)),1.0 + (_Generic((e->gam_cn * fcn[a]),Dual:mulD(e->gam_cn,fcn[a]),default:(e->gam_cn * fcn[a])))),default:((sh->lgam * e->gam) * (1.0 + (e->gam_cn * fcn[a]))));
    refr[t] = sh->refocc - sh->zeffsh;
    gam3[t] = _Generic((e->gam3 * KSH3[sh->l]),Dual:mulD(e->gam3,KSH3[sh->l]),default:(e->gam3 * KSH3[sh->l]));
    gam4[t] = _Generic((((e->gam4 != 0.0) ? (e->gam4) : (K4_FALLBACK)) * KSH4[sh->l]),Dual:mulD((e->gam4 != 0.0) ? (e->gam4) : (K4_FALLBACK),KSH4[sh->l]),default:(((e->gam4 != 0.0) ? (e->gam4) : (K4_FALLBACK)) * KSH4[sh->l]));
    muq[a] += _Generic((mu[t] * qs[t]),Dual:mulD(mu[t],qs[t]),default:(mu[t] * qs[t]));
  }

  if (bx)
    for (int i = 0; (creal(i) < creal(nsh)); i++)
  {
    int a = g->atom[i];
    const El *e = &elem[g->z[a]];
    bcn[a] += _Generic(((((e->sh[g->loc[i]].ipea * e->ipea_cn) * gval[a]) * qs[i]) / (2 * sqrtD(g->cn[a] + 1e-12))),Dual:divD(_Generic((((e->sh[g->loc[i]].ipea * e->ipea_cn) * gval[a]) * qs[i]),Dual:mulD(_Generic(((e->sh[g->loc[i]].ipea * e->ipea_cn) * gval[a]),Dual:mulD(_Generic((e->sh[g->loc[i]].ipea * e->ipea_cn),Dual:mulD(e->sh[g->loc[i]].ipea,e->ipea_cn),default:(e->sh[g->loc[i]].ipea * e->ipea_cn)),gval[a]),default:((e->sh[g->loc[i]].ipea * e->ipea_cn) * gval[a])),qs[i]),default:(((e->sh[g->loc[i]].ipea * e->ipea_cn) * gval[a]) * qs[i])),_Generic((2 * sqrtD(g->cn[a] + 1e-12)),Dual:mulD(2,sqrtD(g->cn[a] + 1e-12)),default:(2 * sqrtD(g->cn[a] + 1e-12)))),default:((((e->sh[g->loc[i]].ipea * e->ipea_cn) * gval[a]) * qs[i]) / (2 * sqrtD(g->cn[a] + 1e-12))));
  }

  for (int i = 0; (creal(i) < creal(nsh)); ++i)
  {
    int ai = g->atom[i];
    for (int j = 0; (creal(j) < creal(nsh)); ++j)
    {
      int aj = g->atom[j];
      int same = ai == aj;
      Dual r = (same) ? (0.0) : (distdual(g->x, ai, aj));
      Dual eta = _Generic((2.0 / ((1.0 / uval[i]) + (1.0 / uval[j]))),Dual:divD(2.0,(_Generic((1.0 / uval[i]),Dual:divD(1.0,uval[i]),default:(1.0 / uval[i]))) + (_Generic((1.0 / uval[j]),Dual:divD(1.0,uval[j]),default:(1.0 / uval[j])))),default:(2.0 / ((1.0 / uval[i]) + (1.0 / uval[j]))));
      Dual ex = expD(_Generic(((-HUBBARD_EXP) * r),Dual:mulD(-HUBBARD_EXP,r),default:((-HUBBARD_EXP) * r)));
      size_t ij = (_Generic((((size_t) i) * nsh_sz),Dual:mulD((size_t) i,nsh_sz),default:(((size_t) i) * nsh_sz))) + ((size_t) j);
      gamma[ij] = _Generic((1.0 / (r + (ex / eta))),Dual:divD(1.0,r + (_Generic((ex / eta),Dual:divD(ex,eta),default:(ex / eta)))),default:(1.0 / (r + (ex / eta))));
      if (same)
      {
        tau[ij] = _Generic((((-K3_ONSITE) * eta) * eta),Dual:mulD(_Generic(((-K3_ONSITE) * eta),Dual:mulD(-K3_ONSITE,eta),default:((-K3_ONSITE) * eta)),eta),default:(((-K3_ONSITE) * eta) * eta));
      }
      else
      {
        Dual x = _Generic((r / eta),Dual:divD(r,eta),default:(r / eta));
        tau[ij] = _Generic((((K3_OFFSITE * x) * (1.0 - ((0.5 * K3_TEXP) * x))) * expD((-K3_TEXP) * x)),Dual:mulD(_Generic(((K3_OFFSITE * x) * (1.0 - ((0.5 * K3_TEXP) * x))),Dual:mulD(_Generic((K3_OFFSITE * x),Dual:mulD(K3_OFFSITE,x),default:(K3_OFFSITE * x)),1.0 - (_Generic(((0.5 * K3_TEXP) * x),Dual:mulD(_Generic((0.5 * K3_TEXP),Dual:mulD(0.5,K3_TEXP),default:(0.5 * K3_TEXP)),x),default:((0.5 * K3_TEXP) * x)))),default:((K3_OFFSITE * x) * (1.0 - ((0.5 * K3_TEXP) * x)))),expD(_Generic(((-K3_TEXP) * x),Dual:mulD(-K3_TEXP,x),default:((-K3_TEXP) * x)))),default:(((K3_OFFSITE * x) * (1.0 - ((0.5 * K3_TEXP) * x))) * expD((-K3_TEXP) * x)));
      }
      if (bx)
      {
        Dual bg = _Generic((qs[i] * ((.5 * qs[j]) + ((same) ? (0) : (refr[j])))),Dual:mulD(qs[i],(_Generic((.5 * qs[j]),Dual:mulD(.5,qs[j]),default:(.5 * qs[j]))) + ((same) ? (0) : (refr[j]))),default:(qs[i] * ((.5 * qs[j]) + ((same) ? (0) : (refr[j])))));
        Dual bt = _Generic(((((qs[i] * qs[i]) * gam3[i]) * qs[j]) / 3),Dual:divD(_Generic((((qs[i] * qs[i]) * gam3[i]) * qs[j]),Dual:mulD(_Generic(((qs[i] * qs[i]) * gam3[i]),Dual:mulD(_Generic((qs[i] * qs[i]),Dual:mulD(qs[i],qs[i]),default:(qs[i] * qs[i])),gam3[i]),default:((qs[i] * qs[i]) * gam3[i])),qs[j]),default:(((qs[i] * qs[i]) * gam3[i]) * qs[j])),3),default:((((qs[i] * qs[i]) * gam3[i]) * qs[j]) / 3));
        Dual be = _Generic(((((bg * gamma[ij]) * gamma[ij]) * ex) / (eta * eta)),Dual:divD(_Generic((((bg * gamma[ij]) * gamma[ij]) * ex),Dual:mulD(_Generic(((bg * gamma[ij]) * gamma[ij]),Dual:mulD(_Generic((bg * gamma[ij]),Dual:mulD(bg,gamma[ij]),default:(bg * gamma[ij])),gamma[ij]),default:((bg * gamma[ij]) * gamma[ij])),ex),default:(((bg * gamma[ij]) * gamma[ij]) * ex)),_Generic((eta * eta),Dual:mulD(eta,eta),default:(eta * eta))),default:((((bg * gamma[ij]) * gamma[ij]) * ex) / (eta * eta)));
        if (same)
          be -= _Generic((((2 * K3_ONSITE) * eta) * bt),Dual:mulD(_Generic(((2 * K3_ONSITE) * eta),Dual:mulD(_Generic((2 * K3_ONSITE),Dual:mulD(2,K3_ONSITE),default:(2 * K3_ONSITE)),eta),default:((2 * K3_ONSITE) * eta)),bt),default:(((2 * K3_ONSITE) * eta) * bt));
        else
        {
          Dual t = _Generic(((K3_TEXP * r) / eta),Dual:divD(_Generic((K3_TEXP * r),Dual:mulD(K3_TEXP,r),default:(K3_TEXP * r)),eta),default:((K3_TEXP * r) / eta));
          Dual dr = _Generic(((((bt * K3_OFFSITE) * ((1 - (2 * t)) + ((.5 * t) * t))) * expD(-t)) / eta),Dual:divD(_Generic((((bt * K3_OFFSITE) * ((1 - (2 * t)) + ((.5 * t) * t))) * expD(-t)),Dual:mulD(_Generic(((bt * K3_OFFSITE) * ((1 - (2 * t)) + ((.5 * t) * t))),Dual:mulD(_Generic((bt * K3_OFFSITE),Dual:mulD(bt,K3_OFFSITE),default:(bt * K3_OFFSITE)),(1 - (_Generic((2 * t),Dual:mulD(2,t),default:(2 * t)))) + (_Generic(((.5 * t) * t),Dual:mulD(_Generic((.5 * t),Dual:mulD(.5,t),default:(.5 * t)),t),default:((.5 * t) * t)))),default:((bt * K3_OFFSITE) * ((1 - (2 * t)) + ((.5 * t) * t)))),expD(-t)),default:(((bt * K3_OFFSITE) * ((1 - (2 * t)) + ((.5 * t) * t))) * expD(-t))),eta),default:((((bt * K3_OFFSITE) * ((1 - (2 * t)) + ((.5 * t) * t))) * expD(-t)) / eta));
          be -= _Generic(((dr * r) / eta),Dual:divD(_Generic((dr * r),Dual:mulD(dr,r),default:(dr * r)),eta),default:((dr * r) / eta));
          radial(g, ai, aj, dr - (_Generic((((bg * gamma[ij]) * gamma[ij]) * (1 - ((HUBBARD_EXP * ex) / eta))),Dual:mulD(_Generic(((bg * gamma[ij]) * gamma[ij]),Dual:mulD(_Generic((bg * gamma[ij]),Dual:mulD(bg,gamma[ij]),default:(bg * gamma[ij])),gamma[ij]),default:((bg * gamma[ij]) * gamma[ij])),1 - (_Generic(((HUBBARD_EXP * ex) / eta),Dual:divD(_Generic((HUBBARD_EXP * ex),Dual:mulD(HUBBARD_EXP,ex),default:(HUBBARD_EXP * ex)),eta),default:((HUBBARD_EXP * ex) / eta)))),default:(((bg * gamma[ij]) * gamma[ij]) * (1 - ((HUBBARD_EXP * ex) / eta))))));
        }
        for (int k = 0; (creal(k) < creal(2)); k++)
        {
          int h = (k) ? (i) : (j);
          int a = g->atom[h];
          const El *e = &elem[g->z[a]];
          bcn[a] += _Generic((((((((be * eta) * eta) / ((2 * uval[h]) * uval[h])) * e->sh[g->loc[h]].lgam) * e->gam) * e->gam_cn) / (2 * sqrtD(g->cn[a] + 1e-12))),Dual:divD(_Generic(((((((be * eta) * eta) / ((2 * uval[h]) * uval[h])) * e->sh[g->loc[h]].lgam) * e->gam) * e->gam_cn),Dual:mulD(_Generic((((((be * eta) * eta) / ((2 * uval[h]) * uval[h])) * e->sh[g->loc[h]].lgam) * e->gam),Dual:mulD(_Generic(((((be * eta) * eta) / ((2 * uval[h]) * uval[h])) * e->sh[g->loc[h]].lgam),Dual:mulD(_Generic((((be * eta) * eta) / ((2 * uval[h]) * uval[h])),Dual:divD(_Generic(((be * eta) * eta),Dual:mulD(_Generic((be * eta),Dual:mulD(be,eta),default:(be * eta)),eta),default:((be * eta) * eta)),_Generic(((2 * uval[h]) * uval[h]),Dual:mulD(_Generic((2 * uval[h]),Dual:mulD(2,uval[h]),default:(2 * uval[h])),uval[h]),default:((2 * uval[h]) * uval[h]))),default:(((be * eta) * eta) / ((2 * uval[h]) * uval[h]))),e->sh[g->loc[h]].lgam),default:((((be * eta) * eta) / ((2 * uval[h]) * uval[h])) * e->sh[g->loc[h]].lgam)),e->gam),default:(((((be * eta) * eta) / ((2 * uval[h]) * uval[h])) * e->sh[g->loc[h]].lgam) * e->gam)),e->gam_cn),default:((((((be * eta) * eta) / ((2 * uval[h]) * uval[h])) * e->sh[g->loc[h]].lgam) * e->gam) * e->gam_cn)),_Generic((2 * sqrtD(g->cn[a] + 1e-12)),Dual:mulD(2,sqrtD(g->cn[a] + 1e-12)),default:(2 * sqrtD(g->cn[a] + 1e-12)))),default:(((((((be * eta) * eta) / ((2 * uval[h]) * uval[h])) * e->sh[g->loc[h]].lgam) * e->gam) * e->gam_cn) / (2 * sqrtD(g->cn[a] + 1e-12))));
        }

      }
    }

  }

  for (int i = 0; (creal(i) < creal(nsh)); ++i)
  {
    int ai = g->atom[i];
    Dual sg = 0.0;
    Dual sr = 0.0;
    Dual st = 0.0;
    for (int j = 0; (creal(j) < creal(nsh)); ++j)
    {
      size_t ij = (_Generic((((size_t) i) * nsh_sz),Dual:mulD((size_t) i,nsh_sz),default:(((size_t) i) * nsh_sz))) + ((size_t) j);
      Dual gij = gamma[ij];
      sg += _Generic((gij * qs[j]),Dual:mulD(gij,qs[j]),default:(gij * qs[j]));
      if (g->atom[j] != ai)
        sr += _Generic((gij * refr[j]),Dual:mulD(gij,refr[j]),default:(gij * refr[j]));
      st += _Generic((tau[ij] * qs[j]),Dual:mulD(tau[ij],qs[j]),default:(tau[ij] * qs[j]));
    }

    gq[i] = sg;
    gr[i] = sr;
    tq[i] = st;
    w3[i] = _Generic(((qs[i] * qs[i]) * gam3[i]),Dual:mulD(_Generic((qs[i] * qs[i]),Dual:mulD(qs[i],qs[i]),default:(qs[i] * qs[i])),gam3[i]),default:((qs[i] * qs[i]) * gam3[i]));
  }

  Dual energy = 0.0;
  for (int i = 0; (creal(i) < creal(nsh)); ++i)
  {
    int ai = g->atom[i];
    Dual qi = qs[i];
    Dual q2 = _Generic((qi * qi),Dual:mulD(qi,qi),default:(qi * qi));
    energy += _Generic(((mu[i] * gval[ai]) * qi),Dual:mulD(_Generic((mu[i] * gval[ai]),Dual:mulD(mu[i],gval[ai]),default:(mu[i] * gval[ai])),qi),default:((mu[i] * gval[ai]) * qi));
    energy += (_Generic(((0.5 * qi) * gq[i]),Dual:mulD(_Generic((0.5 * qi),Dual:mulD(0.5,qi),default:(0.5 * qi)),gq[i]),default:((0.5 * qi) * gq[i]))) + (_Generic((qi * gr[i]),Dual:mulD(qi,gr[i]),default:(qi * gr[i])));
    energy += _Generic((((q2 * gam3[i]) * tq[i]) / 3.0),Dual:divD(_Generic(((q2 * gam3[i]) * tq[i]),Dual:mulD(_Generic((q2 * gam3[i]),Dual:mulD(q2,gam3[i]),default:(q2 * gam3[i])),tq[i]),default:((q2 * gam3[i]) * tq[i])),3.0),default:(((q2 * gam3[i]) * tq[i]) / 3.0));
    energy += _Generic((((gam4[i] * q2) * q2) / 24.0),Dual:divD(_Generic(((gam4[i] * q2) * q2),Dual:mulD(_Generic((gam4[i] * q2),Dual:mulD(gam4[i],q2),default:(gam4[i] * q2)),q2),default:((gam4[i] * q2) * q2)),24.0),default:(((gam4[i] * q2) * q2) / 24.0));
  }

  for (int a = 0; (creal(a) < creal(nat)); ++a)
  {
    int za = g->z[a];
    const El *ea = &elem[za];
    Dual ala = _Generic((ea->arep * (1.0 + (ea->rep_cn * fcn[a]))),Dual:mulD(ea->arep,1.0 + (_Generic((ea->rep_cn * fcn[a]),Dual:mulD(ea->rep_cn,fcn[a]),default:(ea->rep_cn * fcn[a])))),default:(ea->arep * (1.0 + (ea->rep_cn * fcn[a]))));
    for (int b = a + 1; (creal(b) < creal(nat)); ++b)
    {
      int zb = g->z[b];
      const El *eb = &elem[zb];
      Dual r = distdual(g->x, a, b);
      if ((!((creal(r) > creal(1e-12)))) || ((creal(r) > creal(REP_CUTOFF))))
        continue;
      Dual alb = _Generic((eb->arep * (1.0 + (eb->rep_cn * fcn[b]))),Dual:mulD(eb->arep,1.0 + (_Generic((eb->rep_cn * fcn[b]),Dual:mulD(eb->rep_cn,fcn[b]),default:(eb->rep_cn * fcn[b])))),default:(eb->arep * (1.0 + (eb->rep_cn * fcn[b]))));
      Dual alpha = _Generic(((ala * alb) / (ala + alb)),Dual:divD(_Generic((ala * alb),Dual:mulD(ala,alb),default:(ala * alb)),ala + alb),default:((ala * alb) / (ala + alb)));
      Dual x = r + sqrtD(_Generic((ea->rep_roffset * eb->rep_roffset),Dual:mulD(ea->rep_roffset,eb->rep_roffset),default:(ea->rep_roffset * eb->rep_roffset)));
      Dual x_main = (REP_KEXP == 1.5) ? (_Generic((x * sqrtD(x)),Dual:mulD(x,sqrtD(x)),default:(x * sqrtD(x)))) : (powD(x, REP_KEXP));
      Dual x_short = (REP_KEXP_SHORT == 2.0) ? (_Generic((x * x),Dual:mulD(x,x),default:(x * x))) : (powD(x, REP_KEXP_SHORT));
      Dual damp = expD(_Generic(((-alpha) * x_main),Dual:mulD(-alpha,x_main),default:((-alpha) * x_main))) + (_Generic((REP_K_S * expD(((-REP_ALPHA_SHORT) * alpha) * x_short)),Dual:mulD(REP_K_S,expD(_Generic((((-REP_ALPHA_SHORT) * alpha) * x_short),Dual:mulD(_Generic(((-REP_ALPHA_SHORT) * alpha),Dual:mulD(-REP_ALPHA_SHORT,alpha),default:((-REP_ALPHA_SHORT) * alpha)),x_short),default:(((-REP_ALPHA_SHORT) * alpha) * x_short)))),default:(REP_K_S * expD(((-REP_ALPHA_SHORT) * alpha) * x_short))));
      Dual k1 = _Generic((0.5 * (ea->rep_k1 + eb->rep_k1)),Dual:mulD(0.5,ea->rep_k1 + eb->rep_k1),default:(0.5 * (ea->rep_k1 + eb->rep_k1)));
      Dual kp = _Generic((0.5 * (rep_kpen(za) + rep_kpen(zb))),Dual:mulD(0.5,rep_kpen(za) + rep_kpen(zb)),default:(0.5 * (rep_kpen(za) + rep_kpen(zb))));
      Dual rv = pair_rvdw(g, a, b);
      Dual t = _Generic((rv / r),Dual:divD(rv,r),default:(rv / r));
      Dual t2 = _Generic((t * t),Dual:mulD(t,t),default:(t * t));
      Dual poly = (((1.0 + (_Generic((k1 / r),Dual:divD(k1,r),default:(k1 / r)))) + (_Generic((kp * t2),Dual:mulD(kp,t2),default:(kp * t2)))) + (_Generic(((REP_K3 * t2) * t),Dual:mulD(_Generic((REP_K3 * t2),Dual:mulD(REP_K3,t2),default:(REP_K3 * t2)),t),default:((REP_K3 * t2) * t)))) + (_Generic(((REP_K4 * t2) * t2),Dual:mulD(_Generic((REP_K4 * t2),Dual:mulD(REP_K4,t2),default:(REP_K4 * t2)),t2),default:((REP_K4 * t2) * t2)));
      Dual m = _Generic((damp * poly),Dual:mulD(damp,poly),default:(damp * poly));
      Dual zA = _Generic((ea->zeff * (1.0 - (ea->rep_q * qa[a]))),Dual:mulD(ea->zeff,1.0 - (_Generic((ea->rep_q * qa[a]),Dual:mulD(ea->rep_q,qa[a]),default:(ea->rep_q * qa[a])))),default:(ea->zeff * (1.0 - (ea->rep_q * qa[a]))));
      Dual zB = _Generic((eb->zeff * (1.0 - (eb->rep_q * qa[b]))),Dual:mulD(eb->zeff,1.0 - (_Generic((eb->rep_q * qa[b]),Dual:mulD(eb->rep_q,qa[b]),default:(eb->rep_q * qa[b])))),default:(eb->zeff * (1.0 - (eb->rep_q * qa[b]))));
      energy += _Generic(((zA * zB) * m),Dual:mulD(_Generic((zA * zB),Dual:mulD(zA,zB),default:(zA * zB)),m),default:((zA * zB) * m));
      if (bx)
      {
        Dual v = expD(_Generic(((-alpha) * x_main),Dual:mulD(-alpha,x_main),default:((-alpha) * x_main)));
        Dual u = _Generic((REP_K_S * expD(((-REP_ALPHA_SHORT) * alpha) * x_short)),Dual:mulD(REP_K_S,expD(_Generic((((-REP_ALPHA_SHORT) * alpha) * x_short),Dual:mulD(_Generic(((-REP_ALPHA_SHORT) * alpha),Dual:mulD(-REP_ALPHA_SHORT,alpha),default:((-REP_ALPHA_SHORT) * alpha)),x_short),default:(((-REP_ALPHA_SHORT) * alpha) * x_short)))),default:(REP_K_S * expD(((-REP_ALPHA_SHORT) * alpha) * x_short)));
        Dual ba = _Generic(((((-zA) * zB) * poly) * ((v * x_main) + ((u * REP_ALPHA_SHORT) * x_short))),Dual:mulD(_Generic((((-zA) * zB) * poly),Dual:mulD(_Generic(((-zA) * zB),Dual:mulD(-zA,zB),default:((-zA) * zB)),poly),default:(((-zA) * zB) * poly)),(_Generic((v * x_main),Dual:mulD(v,x_main),default:(v * x_main))) + (_Generic(((u * REP_ALPHA_SHORT) * x_short),Dual:mulD(_Generic((u * REP_ALPHA_SHORT),Dual:mulD(u,REP_ALPHA_SHORT),default:(u * REP_ALPHA_SHORT)),x_short),default:((u * REP_ALPHA_SHORT) * x_short)))),default:((((-zA) * zB) * poly) * ((v * x_main) + ((u * REP_ALPHA_SHORT) * x_short))));
        bcn[a] += _Generic(((((((ba * alpha) * alpha) / (ala * ala)) * ea->arep) * ea->rep_cn) / (2 * sqrtD(g->cn[a] + 1e-12))),Dual:divD(_Generic((((((ba * alpha) * alpha) / (ala * ala)) * ea->arep) * ea->rep_cn),Dual:mulD(_Generic(((((ba * alpha) * alpha) / (ala * ala)) * ea->arep),Dual:mulD(_Generic((((ba * alpha) * alpha) / (ala * ala)),Dual:divD(_Generic(((ba * alpha) * alpha),Dual:mulD(_Generic((ba * alpha),Dual:mulD(ba,alpha),default:(ba * alpha)),alpha),default:((ba * alpha) * alpha)),_Generic((ala * ala),Dual:mulD(ala,ala),default:(ala * ala))),default:(((ba * alpha) * alpha) / (ala * ala))),ea->arep),default:((((ba * alpha) * alpha) / (ala * ala)) * ea->arep)),ea->rep_cn),default:(((((ba * alpha) * alpha) / (ala * ala)) * ea->arep) * ea->rep_cn)),_Generic((2 * sqrtD(g->cn[a] + 1e-12)),Dual:mulD(2,sqrtD(g->cn[a] + 1e-12)),default:(2 * sqrtD(g->cn[a] + 1e-12)))),default:((((((ba * alpha) * alpha) / (ala * ala)) * ea->arep) * ea->rep_cn) / (2 * sqrtD(g->cn[a] + 1e-12))));
        bcn[b] += _Generic(((((((ba * alpha) * alpha) / (alb * alb)) * eb->arep) * eb->rep_cn) / (2 * sqrtD(g->cn[b] + 1e-12))),Dual:divD(_Generic((((((ba * alpha) * alpha) / (alb * alb)) * eb->arep) * eb->rep_cn),Dual:mulD(_Generic(((((ba * alpha) * alpha) / (alb * alb)) * eb->arep),Dual:mulD(_Generic((((ba * alpha) * alpha) / (alb * alb)),Dual:divD(_Generic(((ba * alpha) * alpha),Dual:mulD(_Generic((ba * alpha),Dual:mulD(ba,alpha),default:(ba * alpha)),alpha),default:((ba * alpha) * alpha)),_Generic((alb * alb),Dual:mulD(alb,alb),default:(alb * alb))),default:(((ba * alpha) * alpha) / (alb * alb))),eb->arep),default:((((ba * alpha) * alpha) / (alb * alb)) * eb->arep)),eb->rep_cn),default:(((((ba * alpha) * alpha) / (alb * alb)) * eb->arep) * eb->rep_cn)),_Generic((2 * sqrtD(g->cn[b] + 1e-12)),Dual:mulD(2,sqrtD(g->cn[b] + 1e-12)),default:(2 * sqrtD(g->cn[b] + 1e-12)))),default:((((((ba * alpha) * alpha) / (alb * alb)) * eb->arep) * eb->rep_cn) / (2 * sqrtD(g->cn[b] + 1e-12))));
        radial(g, a, b, _Generic((((-zA) * zB) * ((((poly * alpha) * (((v * x_main) * REP_KEXP) + (((u * REP_ALPHA_SHORT) * x_short) * REP_KEXP_SHORT))) / x) + ((damp * ((((k1 / r) + ((2 * kp) * t2)) + (((3 * REP_K3) * t2) * t)) + (((4 * REP_K4) * t2) * t2))) / r))),Dual:mulD(_Generic(((-zA) * zB),Dual:mulD(-zA,zB),default:((-zA) * zB)),(_Generic((((poly * alpha) * (((v * x_main) * REP_KEXP) + (((u * REP_ALPHA_SHORT) * x_short) * REP_KEXP_SHORT))) / x),Dual:divD(_Generic(((poly * alpha) * (((v * x_main) * REP_KEXP) + (((u * REP_ALPHA_SHORT) * x_short) * REP_KEXP_SHORT))),Dual:mulD(_Generic((poly * alpha),Dual:mulD(poly,alpha),default:(poly * alpha)),(_Generic(((v * x_main) * REP_KEXP),Dual:mulD(_Generic((v * x_main),Dual:mulD(v,x_main),default:(v * x_main)),REP_KEXP),default:((v * x_main) * REP_KEXP))) + (_Generic((((u * REP_ALPHA_SHORT) * x_short) * REP_KEXP_SHORT),Dual:mulD(_Generic(((u * REP_ALPHA_SHORT) * x_short),Dual:mulD(_Generic((u * REP_ALPHA_SHORT),Dual:mulD(u,REP_ALPHA_SHORT),default:(u * REP_ALPHA_SHORT)),x_short),default:((u * REP_ALPHA_SHORT) * x_short)),REP_KEXP_SHORT),default:(((u * REP_ALPHA_SHORT) * x_short) * REP_KEXP_SHORT)))),default:((poly * alpha) * (((v * x_main) * REP_KEXP) + (((u * REP_ALPHA_SHORT) * x_short) * REP_KEXP_SHORT)))),x),default:(((poly * alpha) * (((v * x_main) * REP_KEXP) + (((u * REP_ALPHA_SHORT) * x_short) * REP_KEXP_SHORT))) / x))) + (_Generic(((damp * ((((k1 / r) + ((2 * kp) * t2)) + (((3 * REP_K3) * t2) * t)) + (((4 * REP_K4) * t2) * t2))) / r),Dual:divD(_Generic((damp * ((((k1 / r) + ((2 * kp) * t2)) + (((3 * REP_K3) * t2) * t)) + (((4 * REP_K4) * t2) * t2))),Dual:mulD(damp,(((_Generic((k1 / r),Dual:divD(k1,r),default:(k1 / r))) + (_Generic(((2 * kp) * t2),Dual:mulD(_Generic((2 * kp),Dual:mulD(2,kp),default:(2 * kp)),t2),default:((2 * kp) * t2)))) + (_Generic((((3 * REP_K3) * t2) * t),Dual:mulD(_Generic(((3 * REP_K3) * t2),Dual:mulD(_Generic((3 * REP_K3),Dual:mulD(3,REP_K3),default:(3 * REP_K3)),t2),default:((3 * REP_K3) * t2)),t),default:(((3 * REP_K3) * t2) * t)))) + (_Generic((((4 * REP_K4) * t2) * t2),Dual:mulD(_Generic(((4 * REP_K4) * t2),Dual:mulD(_Generic((4 * REP_K4),Dual:mulD(4,REP_K4),default:(4 * REP_K4)),t2),default:((4 * REP_K4) * t2)),t2),default:(((4 * REP_K4) * t2) * t2)))),default:(damp * ((((k1 / r) + ((2 * kp) * t2)) + (((3 * REP_K3) * t2) * t)) + (((4 * REP_K4) * t2) * t2)))),r),default:((damp * ((((k1 / r) + ((2 * kp) * t2)) + (((3 * REP_K3) * t2) * t)) + (((4 * REP_K4) * t2) * t2))) / r)))),default:(((-zA) * zB) * ((((poly * alpha) * (((v * x_main) * REP_KEXP) + (((u * REP_ALPHA_SHORT) * x_short) * REP_KEXP_SHORT))) / x) + ((damp * ((((k1 / r) + ((2 * kp) * t2)) + (((3 * REP_K3) * t2) * t)) + (((4 * REP_K4) * t2) * t2))) / r)))));
      }
      vrep[a] += _Generic(((((-ea->zeff) * ea->rep_q) * zB) * m),Dual:mulD(_Generic((((-ea->zeff) * ea->rep_q) * zB),Dual:mulD(_Generic(((-ea->zeff) * ea->rep_q),Dual:mulD(-ea->zeff,ea->rep_q),default:((-ea->zeff) * ea->rep_q)),zB),default:(((-ea->zeff) * ea->rep_q) * zB)),m),default:((((-ea->zeff) * ea->rep_q) * zB) * m));
      vrep[b] += _Generic(((((-eb->zeff) * eb->rep_q) * zA) * m),Dual:mulD(_Generic((((-eb->zeff) * eb->rep_q) * zA),Dual:mulD(_Generic(((-eb->zeff) * eb->rep_q),Dual:mulD(-eb->zeff,eb->rep_q),default:((-eb->zeff) * eb->rep_q)),zA),default:(((-eb->zeff) * eb->rep_q) * zA)),m),default:((((-eb->zeff) * eb->rep_q) * zA) * m));
    }

  }

  for (int i = 0; (creal(i) < creal(nsh)); ++i)
  {
    int ai = g->atom[i];
    Dual qi = qs[i];
    Dual vi = (_Generic((mu[i] * gval[ai]),Dual:mulD(mu[i],gval[ai]),default:(mu[i] * gval[ai]))) + (_Generic((muq[ai] * dgval[ai]),Dual:mulD(muq[ai],dgval[ai]),default:(muq[ai] * dgval[ai])));
    vi += gq[i] + gr[i];
    Dual tw = 0.0;
    for (int j = 0; (creal(j) < creal(nsh)); ++j)
      tw += _Generic((w3[j] * tau[(((size_t) i) * nsh_sz) + ((size_t) j)]),Dual:mulD(w3[j],tau[(_Generic((((size_t) i) * nsh_sz),Dual:mulD((size_t) i,nsh_sz),default:(((size_t) i) * nsh_sz))) + ((size_t) j)]),default:(w3[j] * tau[(((size_t) i) * nsh_sz) + ((size_t) j)]));

    vi += _Generic((((((2.0 * qi) * gam3[i]) * tq[i]) + tw) / 3.0),Dual:divD((_Generic((((2.0 * qi) * gam3[i]) * tq[i]),Dual:mulD(_Generic(((2.0 * qi) * gam3[i]),Dual:mulD(_Generic((2.0 * qi),Dual:mulD(2.0,qi),default:(2.0 * qi)),gam3[i]),default:((2.0 * qi) * gam3[i])),tq[i]),default:(((2.0 * qi) * gam3[i]) * tq[i]))) + tw,3.0),default:(((((2.0 * qi) * gam3[i]) * tq[i]) + tw) / 3.0));
    vi += _Generic(((((gam4[i] * qi) * qi) * qi) / 6.0),Dual:divD(_Generic((((gam4[i] * qi) * qi) * qi),Dual:mulD(_Generic(((gam4[i] * qi) * qi),Dual:mulD(_Generic((gam4[i] * qi),Dual:mulD(gam4[i],qi),default:(gam4[i] * qi)),qi),default:((gam4[i] * qi) * qi)),qi),default:(((gam4[i] * qi) * qi) * qi)),6.0),default:((((gam4[i] * qi) * qi) * qi) / 6.0));
    vi += vrep[ai];
    vs[i] += vi;
  }

  free(buf);
  return energy;
}

;
Dual aesdual(const Gdual *g, const Dual *qa, const Dual *d, const Dual *quad, Dual *va, Dual *vdip, Dual *vquad)
{
  if ((!g) || ((creal(g->n) <= creal(0))))
    return 0.0;
  const int nat = g->n;
  const size_t nat_sz = (size_t) nat;
  Dual *buf = malloc(_Generic(((5 * nat_sz) * (sizeof(Dual))),Dual:mulD(_Generic((5 * nat_sz),Dual:mulD(5,nat_sz),default:(5 * nat_sz)),sizeof(Dual)),default:((5 * nat_sz) * (sizeof(Dual)))));
  if (!buf)
    return NAN;
  Dual *fcn = buf;
  Dual *cscale = fcn + nat_sz;
  Dual *dsc = cscale + nat_sz;
  for (int a = 0; (creal(a) < creal(nat)); ++a)
  {
    int z = g->z[a];
    fcn[a] = sqrt_cn(g->cn[a]);
    cscale[a] = 1.0 + (_Generic((elem[z].aes_dip_scale * fcn[a]),Dual:mulD(elem[z].aes_dip_scale,fcn[a]),default:(elem[z].aes_dip_scale * fcn[a])));
    for (int x = 0; (creal(x) < creal(3)); ++x)
      dsc[(_Generic((3 * a),Dual:mulD(3,a),default:(3 * a))) + x] = _Generic((cscale[a] * d[(3 * a) + x]),Dual:mulD(cscale[a],d[(_Generic((3 * a),Dual:mulD(3,a),default:(3 * a))) + x]),default:(cscale[a] * d[(3 * a) + x]));

  }

  const Dual w6[6] = {1.0, 2.0, 1.0, 2.0, 2.0, 1.0};
  Dual energy = 0.0;
  for (int i = 1; (creal(i) < creal(nat)); ++i)
  {
    const Dual *di = dsc + (_Generic((3 * i),Dual:mulD(3,i),default:(3 * i)));
    const Dual *qi = quad + (_Generic((6 * i),Dual:mulD(6,i),default:(6 * i)));
    Dual Qi[3][3] = {{qi[0], qi[1], qi[3]}, {qi[1], qi[2], qi[4]}, {qi[3], qi[4], qi[5]}};
    for (int j = 0; (creal(j) < creal(i)); ++j)
    {
      Dual r[3] = {g->x[(_Generic((3 * j),Dual:mulD(3,j),default:(3 * j))) + 0] - g->x[(_Generic((3 * i),Dual:mulD(3,i),default:(3 * i))) + 0], g->x[(_Generic((3 * j),Dual:mulD(3,j),default:(3 * j))) + 1] - g->x[(_Generic((3 * i),Dual:mulD(3,i),default:(3 * i))) + 1], g->x[(_Generic((3 * j),Dual:mulD(3,j),default:(3 * j))) + 2] - g->x[(_Generic((3 * i),Dual:mulD(3,i),default:(3 * i))) + 2]};
      Dual r2 = ((_Generic((r[0] * r[0]),Dual:mulD(r[0],r[0]),default:(r[0] * r[0]))) + (_Generic((r[1] * r[1]),Dual:mulD(r[1],r[1]),default:(r[1] * r[1])))) + (_Generic((r[2] * r[2]),Dual:mulD(r[2],r[2]),default:(r[2] * r[2])));
      if (!((creal(r2) > creal(0.0))))
        continue;
      Dual rr_len = sqrtD(r2);
      Dual rbar = pair_rvdw(g, i, j);
      Dual invr3 = _Generic((1.0 / (rr_len * r2)),Dual:divD(1.0,_Generic((rr_len * r2),Dual:mulD(rr_len,r2),default:(rr_len * r2))),default:(1.0 / (rr_len * r2)));
      Dual invr5 = _Generic((invr3 / r2),Dual:divD(invr3,r2),default:(invr3 / r2));
      Dual invr7 = _Generic((invr5 / r2),Dual:divD(invr5,r2),default:(invr5 / r2));
      Dual invr9 = _Generic((invr7 / r2),Dual:divD(invr7,r2),default:(invr7 / r2));
      Dual invpow[4] = {invr3, invr5, invr7, invr9};
      Dual gk[4];
      for (int n = 0; (creal(n) < creal(4)); ++n)
      {
        Dual damp = 1.0 - erfD(_Generic(((-AES_KEXP[n]) * (rr_len - rbar)),Dual:mulD(-AES_KEXP[n],rr_len - rbar),default:((-AES_KEXP[n]) * (rr_len - rbar))));
        gk[n] = _Generic((((0.5 * AES_KDMP[n]) * damp) * invpow[n]),Dual:mulD(_Generic(((0.5 * AES_KDMP[n]) * damp),Dual:mulD(_Generic((0.5 * AES_KDMP[n]),Dual:mulD(0.5,AES_KDMP[n]),default:(0.5 * AES_KDMP[n])),damp),default:((0.5 * AES_KDMP[n]) * damp)),invpow[n]),default:(((0.5 * AES_KDMP[n]) * damp) * invpow[n]));
      }

      Dual g3 = gk[0];
      Dual g5 = gk[1];
      Dual g7 = gk[2];
      Dual g9 = _Generic((gk[3] / 3.0),Dual:divD(gk[3],3.0),default:(gk[3] / 3.0));
      const Dual *dj = dsc + (_Generic((3 * j),Dual:mulD(3,j),default:(3 * j)));
      const Dual *qj_raw = quad + (_Generic((6 * j),Dual:mulD(6,j),default:(6 * j)));
      Dual Qj[3][3] = {{qj_raw[0], qj_raw[1], qj_raw[3]}, {qj_raw[1], qj_raw[2], qj_raw[4]}, {qj_raw[3], qj_raw[4], qj_raw[5]}};
      Dual qir[3];
      Dual qjr[3];
      Dual Qidj[3];
      Dual Qjdi[3];
      for (int x = 0; (creal(x) < creal(3)); ++x)
      {
        qir[x] = ((_Generic((Qi[x][0] * r[0]),Dual:mulD(Qi[x][0],r[0]),default:(Qi[x][0] * r[0]))) + (_Generic((Qi[x][1] * r[1]),Dual:mulD(Qi[x][1],r[1]),default:(Qi[x][1] * r[1])))) + (_Generic((Qi[x][2] * r[2]),Dual:mulD(Qi[x][2],r[2]),default:(Qi[x][2] * r[2])));
        qjr[x] = ((_Generic((Qj[x][0] * r[0]),Dual:mulD(Qj[x][0],r[0]),default:(Qj[x][0] * r[0]))) + (_Generic((Qj[x][1] * r[1]),Dual:mulD(Qj[x][1],r[1]),default:(Qj[x][1] * r[1])))) + (_Generic((Qj[x][2] * r[2]),Dual:mulD(Qj[x][2],r[2]),default:(Qj[x][2] * r[2])));
        Qidj[x] = ((_Generic((Qi[x][0] * dj[0]),Dual:mulD(Qi[x][0],dj[0]),default:(Qi[x][0] * dj[0]))) + (_Generic((Qi[x][1] * dj[1]),Dual:mulD(Qi[x][1],dj[1]),default:(Qi[x][1] * dj[1])))) + (_Generic((Qi[x][2] * dj[2]),Dual:mulD(Qi[x][2],dj[2]),default:(Qi[x][2] * dj[2])));
        Qjdi[x] = ((_Generic((Qj[x][0] * di[0]),Dual:mulD(Qj[x][0],di[0]),default:(Qj[x][0] * di[0]))) + (_Generic((Qj[x][1] * di[1]),Dual:mulD(Qj[x][1],di[1]),default:(Qj[x][1] * di[1])))) + (_Generic((Qj[x][2] * di[2]),Dual:mulD(Qj[x][2],di[2]),default:(Qj[x][2] * di[2])));
      }

      Dual rqir = ((_Generic((r[0] * qir[0]),Dual:mulD(r[0],qir[0]),default:(r[0] * qir[0]))) + (_Generic((r[1] * qir[1]),Dual:mulD(r[1],qir[1]),default:(r[1] * qir[1])))) + (_Generic((r[2] * qir[2]),Dual:mulD(r[2],qir[2]),default:(r[2] * qir[2])));
      Dual rqjr = ((_Generic((r[0] * qjr[0]),Dual:mulD(r[0],qjr[0]),default:(r[0] * qjr[0]))) + (_Generic((r[1] * qjr[1]),Dual:mulD(r[1],qjr[1]),default:(r[1] * qjr[1])))) + (_Generic((r[2] * qjr[2]),Dual:mulD(r[2],qjr[2]),default:(r[2] * qjr[2])));
      Dual dir = ((_Generic((r[0] * di[0]),Dual:mulD(r[0],di[0]),default:(r[0] * di[0]))) + (_Generic((r[1] * di[1]),Dual:mulD(r[1],di[1]),default:(r[1] * di[1])))) + (_Generic((r[2] * di[2]),Dual:mulD(r[2],di[2]),default:(r[2] * di[2])));
      Dual djr = ((_Generic((r[0] * dj[0]),Dual:mulD(r[0],dj[0]),default:(r[0] * dj[0]))) + (_Generic((r[1] * dj[1]),Dual:mulD(r[1],dj[1]),default:(r[1] * dj[1])))) + (_Generic((r[2] * dj[2]),Dual:mulD(r[2],dj[2]),default:(r[2] * dj[2])));
      Dual rQidj = ((_Generic((r[0] * Qidj[0]),Dual:mulD(r[0],Qidj[0]),default:(r[0] * Qidj[0]))) + (_Generic((r[1] * Qidj[1]),Dual:mulD(r[1],Qidj[1]),default:(r[1] * Qidj[1])))) + (_Generic((r[2] * Qidj[2]),Dual:mulD(r[2],Qidj[2]),default:(r[2] * Qidj[2])));
      Dual rQjdi = ((_Generic((r[0] * Qjdi[0]),Dual:mulD(r[0],Qjdi[0]),default:(r[0] * Qjdi[0]))) + (_Generic((r[1] * Qjdi[1]),Dual:mulD(r[1],Qjdi[1]),default:(r[1] * Qjdi[1])))) + (_Generic((r[2] * Qjdi[2]),Dual:mulD(r[2],Qjdi[2]),default:(r[2] * Qjdi[2])));
      Dual di_dj = ((_Generic((di[0] * dj[0]),Dual:mulD(di[0],dj[0]),default:(di[0] * dj[0]))) + (_Generic((di[1] * dj[1]),Dual:mulD(di[1],dj[1]),default:(di[1] * dj[1])))) + (_Generic((di[2] * dj[2]),Dual:mulD(di[2],dj[2]),default:(di[2] * dj[2])));
      Dual qir_qjr = ((_Generic((qir[0] * qjr[0]),Dual:mulD(qir[0],qjr[0]),default:(qir[0] * qjr[0]))) + (_Generic((qir[1] * qjr[1]),Dual:mulD(qir[1],qjr[1]),default:(qir[1] * qjr[1])))) + (_Generic((qir[2] * qjr[2]),Dual:mulD(qir[2],qjr[2]),default:(qir[2] * qjr[2])));
      Dual trQ = 0.0;
      for (int a = 0; (creal(a) < creal(3)); ++a)
        for (int b = 0; (creal(b) < creal(3)); ++b)
        trQ += _Generic((Qi[a][b] * Qj[a][b]),Dual:mulD(Qi[a][b],Qj[a][b]),default:(Qi[a][b] * Qj[a][b]));


      Dual chi = qa[i];
      Dual chj = qa[j];
      Dual e_qd = (_Generic((chj * dir),Dual:mulD(chj,dir),default:(chj * dir))) - (_Generic((chi * djr),Dual:mulD(chi,djr),default:(chi * djr)));
      Dual e_qq = (_Generic((chj * rqir),Dual:mulD(chj,rqir),default:(chj * rqir))) + (_Generic((chi * rqjr),Dual:mulD(chi,rqjr),default:(chi * rqjr)));
      Dual e_dd = (_Generic((di_dj * r2),Dual:mulD(di_dj,r2),default:(di_dj * r2))) - (_Generic(((3.0 * djr) * dir),Dual:mulD(_Generic((3.0 * djr),Dual:mulD(3.0,djr),default:(3.0 * djr)),dir),default:((3.0 * djr) * dir)));
      Dual e_dq = ((_Generic(((5.0 * rqir) * djr),Dual:mulD(_Generic((5.0 * rqir),Dual:mulD(5.0,rqir),default:(5.0 * rqir)),djr),default:((5.0 * rqir) * djr))) - (_Generic(((2.0 * rQidj) * r2),Dual:mulD(_Generic((2.0 * rQidj),Dual:mulD(2.0,rQidj),default:(2.0 * rQidj)),r2),default:((2.0 * rQidj) * r2)))) - ((_Generic(((5.0 * dir) * rqjr),Dual:mulD(_Generic((5.0 * dir),Dual:mulD(5.0,dir),default:(5.0 * dir)),rqjr),default:((5.0 * dir) * rqjr))) - (_Generic(((2.0 * rQjdi) * r2),Dual:mulD(_Generic((2.0 * rQjdi),Dual:mulD(2.0,rQjdi),default:(2.0 * rQjdi)),r2),default:((2.0 * rQjdi) * r2))));
      Dual e_q2 = ((_Generic(((35.0 * rqir) * rqjr),Dual:mulD(_Generic((35.0 * rqir),Dual:mulD(35.0,rqir),default:(35.0 * rqir)),rqjr),default:((35.0 * rqir) * rqjr))) - (_Generic(((20.0 * qir_qjr) * r2),Dual:mulD(_Generic((20.0 * qir_qjr),Dual:mulD(20.0,qir_qjr),default:(20.0 * qir_qjr)),r2),default:((20.0 * qir_qjr) * r2)))) + (_Generic((((3.0 * trQ) * r2) * r2),Dual:mulD(_Generic(((3.0 * trQ) * r2),Dual:mulD(_Generic((3.0 * trQ),Dual:mulD(3.0,trQ),default:(3.0 * trQ)),r2),default:((3.0 * trQ) * r2)),r2),default:(((3.0 * trQ) * r2) * r2)));
      energy += (((_Generic((e_qd * g3),Dual:mulD(e_qd,g3),default:(e_qd * g3))) + (_Generic(((e_qq + e_dd) * g5),Dual:mulD(e_qq + e_dd,g5),default:((e_qq + e_dd) * g5)))) - (_Generic((e_dq * g7),Dual:mulD(e_dq,g7),default:(e_dq * g7)))) + (_Generic((e_q2 * g9),Dual:mulD(e_q2,g9),default:(e_q2 * g9)));
      if (bx)
      {
        Dual h[4] = {e_qd, e_qq + e_dd, -e_dq, _Generic((e_q2 / 3),Dual:divD(e_q2,3),default:(e_q2 / 3))};
        Dual dr = 0;
        for (int k = 0; (creal(k) < creal(4)); k++)
        {
          Dual t = _Generic((AES_KEXP[k] * (rr_len - rbar)),Dual:mulD(AES_KEXP[k],rr_len - rbar),default:(AES_KEXP[k] * (rr_len - rbar)));
          dr += _Generic((h[k] * (((((AES_KDMP[k] * AES_KEXP[k]) * invpow[k]) * expD((-t) * t)) / SQRTPI) - (((3 + (2 * k)) * gk[k]) / rr_len))),Dual:mulD(h[k],(_Generic(((((AES_KDMP[k] * AES_KEXP[k]) * invpow[k]) * expD((-t) * t)) / SQRTPI),Dual:divD(_Generic((((AES_KDMP[k] * AES_KEXP[k]) * invpow[k]) * expD((-t) * t)),Dual:mulD(_Generic(((AES_KDMP[k] * AES_KEXP[k]) * invpow[k]),Dual:mulD(_Generic((AES_KDMP[k] * AES_KEXP[k]),Dual:mulD(AES_KDMP[k],AES_KEXP[k]),default:(AES_KDMP[k] * AES_KEXP[k])),invpow[k]),default:((AES_KDMP[k] * AES_KEXP[k]) * invpow[k])),expD(_Generic(((-t) * t),Dual:mulD(-t,t),default:((-t) * t)))),default:(((AES_KDMP[k] * AES_KEXP[k]) * invpow[k]) * expD((-t) * t))),SQRTPI),default:((((AES_KDMP[k] * AES_KEXP[k]) * invpow[k]) * expD((-t) * t)) / SQRTPI))) - (_Generic((((3 + (2 * k)) * gk[k]) / rr_len),Dual:divD(_Generic(((3 + (2 * k)) * gk[k]),Dual:mulD(3 + (_Generic((2 * k),Dual:mulD(2,k),default:(2 * k))),gk[k]),default:((3 + (2 * k)) * gk[k])),rr_len),default:(((3 + (2 * k)) * gk[k]) / rr_len)))),default:(h[k] * (((((AES_KDMP[k] * AES_KEXP[k]) * invpow[k]) * expD((-t) * t)) / SQRTPI) - (((3 + (2 * k)) * gk[k]) / rr_len))));
        }

        radial(g, i, j, dr);
        for (int k = 0; (creal(k) < creal(3)); k++)
        {
          Dual v = 0;
          for (int t = 0; (creal(t) < creal(3)); t++)
            v += (_Generic((Qi[k][t] * qjr[t]),Dual:mulD(Qi[k][t],qjr[t]),default:(Qi[k][t] * qjr[t]))) + (_Generic((Qj[k][t] * qir[t]),Dual:mulD(Qj[k][t],qir[t]),default:(Qj[k][t] * qir[t])));

          Dual u = (((_Generic((((chj * di[k]) - (chi * dj[k])) * g3),Dual:mulD((_Generic((chj * di[k]),Dual:mulD(chj,di[k]),default:(chj * di[k]))) - (_Generic((chi * dj[k]),Dual:mulD(chi,dj[k]),default:(chi * dj[k]))),g3),default:(((chj * di[k]) - (chi * dj[k])) * g3))) + (_Generic((((2 * (((chj * qir[k]) + (chi * qjr[k])) + (di_dj * r[k]))) - (3 * ((djr * di[k]) + (dir * dj[k])))) * g5),Dual:mulD((_Generic((2 * (((chj * qir[k]) + (chi * qjr[k])) + (di_dj * r[k]))),Dual:mulD(2,((_Generic((chj * qir[k]),Dual:mulD(chj,qir[k]),default:(chj * qir[k]))) + (_Generic((chi * qjr[k]),Dual:mulD(chi,qjr[k]),default:(chi * qjr[k])))) + (_Generic((di_dj * r[k]),Dual:mulD(di_dj,r[k]),default:(di_dj * r[k])))),default:(2 * (((chj * qir[k]) + (chi * qjr[k])) + (di_dj * r[k]))))) - (_Generic((3 * ((djr * di[k]) + (dir * dj[k]))),Dual:mulD(3,(_Generic((djr * di[k]),Dual:mulD(djr,di[k]),default:(djr * di[k]))) + (_Generic((dir * dj[k]),Dual:mulD(dir,dj[k]),default:(dir * dj[k])))),default:(3 * ((djr * di[k]) + (dir * dj[k]))))),g5),default:(((2 * (((chj * qir[k]) + (chi * qjr[k])) + (di_dj * r[k]))) - (3 * ((djr * di[k]) + (dir * dj[k])))) * g5)))) - (_Generic(((((5 * (((((2 * qir[k]) * djr) + (rqir * dj[k])) - (di[k] * rqjr)) - ((2 * dir) * qjr[k]))) - ((2 * (Qidj[k] - Qjdi[k])) * r2)) - ((4 * (rQidj - rQjdi)) * r[k])) * g7),Dual:mulD(((_Generic((5 * (((((2 * qir[k]) * djr) + (rqir * dj[k])) - (di[k] * rqjr)) - ((2 * dir) * qjr[k]))),Dual:mulD(5,(((_Generic(((2 * qir[k]) * djr),Dual:mulD(_Generic((2 * qir[k]),Dual:mulD(2,qir[k]),default:(2 * qir[k])),djr),default:((2 * qir[k]) * djr))) + (_Generic((rqir * dj[k]),Dual:mulD(rqir,dj[k]),default:(rqir * dj[k])))) - (_Generic((di[k] * rqjr),Dual:mulD(di[k],rqjr),default:(di[k] * rqjr)))) - (_Generic(((2 * dir) * qjr[k]),Dual:mulD(_Generic((2 * dir),Dual:mulD(2,dir),default:(2 * dir)),qjr[k]),default:((2 * dir) * qjr[k])))),default:(5 * (((((2 * qir[k]) * djr) + (rqir * dj[k])) - (di[k] * rqjr)) - ((2 * dir) * qjr[k]))))) - (_Generic(((2 * (Qidj[k] - Qjdi[k])) * r2),Dual:mulD(_Generic((2 * (Qidj[k] - Qjdi[k])),Dual:mulD(2,Qidj[k] - Qjdi[k]),default:(2 * (Qidj[k] - Qjdi[k]))),r2),default:((2 * (Qidj[k] - Qjdi[k])) * r2)))) - (_Generic(((4 * (rQidj - rQjdi)) * r[k]),Dual:mulD(_Generic((4 * (rQidj - rQjdi)),Dual:mulD(4,rQidj - rQjdi),default:(4 * (rQidj - rQjdi))),r[k]),default:((4 * (rQidj - rQjdi)) * r[k]))),g7),default:((((5 * (((((2 * qir[k]) * djr) + (rqir * dj[k])) - (di[k] * rqjr)) - ((2 * dir) * qjr[k]))) - ((2 * (Qidj[k] - Qjdi[k])) * r2)) - ((4 * (rQidj - rQjdi)) * r[k])) * g7)))) + (_Generic(((((70 * ((qir[k] * rqjr) + (rqir * qjr[k]))) - (20 * ((v * r2) + ((2 * qir_qjr) * r[k])))) + (((12 * trQ) * r2) * r[k])) * g9),Dual:mulD(((_Generic((70 * ((qir[k] * rqjr) + (rqir * qjr[k]))),Dual:mulD(70,(_Generic((qir[k] * rqjr),Dual:mulD(qir[k],rqjr),default:(qir[k] * rqjr))) + (_Generic((rqir * qjr[k]),Dual:mulD(rqir,qjr[k]),default:(rqir * qjr[k])))),default:(70 * ((qir[k] * rqjr) + (rqir * qjr[k]))))) - (_Generic((20 * ((v * r2) + ((2 * qir_qjr) * r[k]))),Dual:mulD(20,(_Generic((v * r2),Dual:mulD(v,r2),default:(v * r2))) + (_Generic(((2 * qir_qjr) * r[k]),Dual:mulD(_Generic((2 * qir_qjr),Dual:mulD(2,qir_qjr),default:(2 * qir_qjr)),r[k]),default:((2 * qir_qjr) * r[k])))),default:(20 * ((v * r2) + ((2 * qir_qjr) * r[k])))))) + (_Generic((((12 * trQ) * r2) * r[k]),Dual:mulD(_Generic(((12 * trQ) * r2),Dual:mulD(_Generic((12 * trQ),Dual:mulD(12,trQ),default:(12 * trQ)),r2),default:((12 * trQ) * r2)),r[k]),default:(((12 * trQ) * r2) * r[k]))),g9),default:((((70 * ((qir[k] * rqjr) + (rqir * qjr[k]))) - (20 * ((v * r2) + ((2 * qir_qjr) * r[k])))) + (((12 * trQ) * r2) * r[k])) * g9)));
          bx[(_Generic((3 * j),Dual:mulD(3,j),default:(3 * j))) + k] += u;
          bx[(_Generic((3 * i),Dual:mulD(3,i),default:(3 * i))) + k] -= u;
        }

      }
      Dual rr6[6] = {_Generic((r[0] * r[0]),Dual:mulD(r[0],r[0]),default:(r[0] * r[0])), _Generic(((2.0 * r[0]) * r[1]),Dual:mulD(_Generic((2.0 * r[0]),Dual:mulD(2.0,r[0]),default:(2.0 * r[0])),r[1]),default:((2.0 * r[0]) * r[1])), _Generic((r[1] * r[1]),Dual:mulD(r[1],r[1]),default:(r[1] * r[1])), _Generic(((2.0 * r[0]) * r[2]),Dual:mulD(_Generic((2.0 * r[0]),Dual:mulD(2.0,r[0]),default:(2.0 * r[0])),r[2]),default:((2.0 * r[0]) * r[2])), _Generic(((2.0 * r[1]) * r[2]),Dual:mulD(_Generic((2.0 * r[1]),Dual:mulD(2.0,r[1]),default:(2.0 * r[1])),r[2]),default:((2.0 * r[1]) * r[2])), _Generic((r[2] * r[2]),Dual:mulD(r[2],r[2]),default:(r[2] * r[2]))};
      Dual rdj[6] = {_Generic((r[0] * dj[0]),Dual:mulD(r[0],dj[0]),default:(r[0] * dj[0])), (_Generic((r[0] * dj[1]),Dual:mulD(r[0],dj[1]),default:(r[0] * dj[1]))) + (_Generic((r[1] * dj[0]),Dual:mulD(r[1],dj[0]),default:(r[1] * dj[0]))), _Generic((r[1] * dj[1]),Dual:mulD(r[1],dj[1]),default:(r[1] * dj[1])), (_Generic((r[0] * dj[2]),Dual:mulD(r[0],dj[2]),default:(r[0] * dj[2]))) + (_Generic((r[2] * dj[0]),Dual:mulD(r[2],dj[0]),default:(r[2] * dj[0]))), (_Generic((r[1] * dj[2]),Dual:mulD(r[1],dj[2]),default:(r[1] * dj[2]))) + (_Generic((r[2] * dj[1]),Dual:mulD(r[2],dj[1]),default:(r[2] * dj[1]))), _Generic((r[2] * dj[2]),Dual:mulD(r[2],dj[2]),default:(r[2] * dj[2]))};
      Dual rdi[6] = {_Generic((r[0] * di[0]),Dual:mulD(r[0],di[0]),default:(r[0] * di[0])), (_Generic((r[0] * di[1]),Dual:mulD(r[0],di[1]),default:(r[0] * di[1]))) + (_Generic((r[1] * di[0]),Dual:mulD(r[1],di[0]),default:(r[1] * di[0]))), _Generic((r[1] * di[1]),Dual:mulD(r[1],di[1]),default:(r[1] * di[1])), (_Generic((r[0] * di[2]),Dual:mulD(r[0],di[2]),default:(r[0] * di[2]))) + (_Generic((r[2] * di[0]),Dual:mulD(r[2],di[0]),default:(r[2] * di[0]))), (_Generic((r[1] * di[2]),Dual:mulD(r[1],di[2]),default:(r[1] * di[2]))) + (_Generic((r[2] * di[1]),Dual:mulD(r[2],di[1]),default:(r[2] * di[1]))), _Generic((r[2] * di[2]),Dual:mulD(r[2],di[2]),default:(r[2] * di[2]))};
      Dual rqj[6] = {_Generic((r[0] * qjr[0]),Dual:mulD(r[0],qjr[0]),default:(r[0] * qjr[0])), (_Generic((r[0] * qjr[1]),Dual:mulD(r[0],qjr[1]),default:(r[0] * qjr[1]))) + (_Generic((r[1] * qjr[0]),Dual:mulD(r[1],qjr[0]),default:(r[1] * qjr[0]))), _Generic((r[1] * qjr[1]),Dual:mulD(r[1],qjr[1]),default:(r[1] * qjr[1])), (_Generic((r[0] * qjr[2]),Dual:mulD(r[0],qjr[2]),default:(r[0] * qjr[2]))) + (_Generic((r[2] * qjr[0]),Dual:mulD(r[2],qjr[0]),default:(r[2] * qjr[0]))), (_Generic((r[1] * qjr[2]),Dual:mulD(r[1],qjr[2]),default:(r[1] * qjr[2]))) + (_Generic((r[2] * qjr[1]),Dual:mulD(r[2],qjr[1]),default:(r[2] * qjr[1]))), _Generic((r[2] * qjr[2]),Dual:mulD(r[2],qjr[2]),default:(r[2] * qjr[2]))};
      Dual rqi[6] = {_Generic((r[0] * qir[0]),Dual:mulD(r[0],qir[0]),default:(r[0] * qir[0])), (_Generic((r[0] * qir[1]),Dual:mulD(r[0],qir[1]),default:(r[0] * qir[1]))) + (_Generic((r[1] * qir[0]),Dual:mulD(r[1],qir[0]),default:(r[1] * qir[0]))), _Generic((r[1] * qir[1]),Dual:mulD(r[1],qir[1]),default:(r[1] * qir[1])), (_Generic((r[0] * qir[2]),Dual:mulD(r[0],qir[2]),default:(r[0] * qir[2]))) + (_Generic((r[2] * qir[0]),Dual:mulD(r[2],qir[0]),default:(r[2] * qir[0]))), (_Generic((r[1] * qir[2]),Dual:mulD(r[1],qir[2]),default:(r[1] * qir[2]))) + (_Generic((r[2] * qir[1]),Dual:mulD(r[2],qir[1]),default:(r[2] * qir[1]))), _Generic((r[2] * qir[2]),Dual:mulD(r[2],qir[2]),default:(r[2] * qir[2]))};
      va[j] += (_Generic((dir * g3),Dual:mulD(dir,g3),default:(dir * g3))) + (_Generic((rqir * g5),Dual:mulD(rqir,g5),default:(rqir * g5)));
      va[i] += (_Generic(((-djr) * g3),Dual:mulD(-djr,g3),default:((-djr) * g3))) + (_Generic((rqjr * g5),Dual:mulD(rqjr,g5),default:(rqjr * g5)));
      Dual ci = cscale[i];
      Dual cj = cscale[j];
      for (int x = 0; (creal(x) < creal(3)); ++x)
      {
        Dual vdi = ((_Generic(((chj * r[x]) * g3),Dual:mulD(_Generic((chj * r[x]),Dual:mulD(chj,r[x]),default:(chj * r[x])),g3),default:((chj * r[x]) * g3))) + (_Generic((((dj[x] * r2) - ((3.0 * r[x]) * djr)) * g5),Dual:mulD((_Generic((dj[x] * r2),Dual:mulD(dj[x],r2),default:(dj[x] * r2))) - (_Generic(((3.0 * r[x]) * djr),Dual:mulD(_Generic((3.0 * r[x]),Dual:mulD(3.0,r[x]),default:(3.0 * r[x])),djr),default:((3.0 * r[x]) * djr))),g5),default:(((dj[x] * r2) - ((3.0 * r[x]) * djr)) * g5)))) + (_Generic(((((5.0 * r[x]) * rqjr) - ((2.0 * r2) * qjr[x])) * g7),Dual:mulD((_Generic(((5.0 * r[x]) * rqjr),Dual:mulD(_Generic((5.0 * r[x]),Dual:mulD(5.0,r[x]),default:(5.0 * r[x])),rqjr),default:((5.0 * r[x]) * rqjr))) - (_Generic(((2.0 * r2) * qjr[x]),Dual:mulD(_Generic((2.0 * r2),Dual:mulD(2.0,r2),default:(2.0 * r2)),qjr[x]),default:((2.0 * r2) * qjr[x]))),g7),default:((((5.0 * r[x]) * rqjr) - ((2.0 * r2) * qjr[x])) * g7)));
        Dual vdj = ((_Generic((((-chi) * r[x]) * g3),Dual:mulD(_Generic(((-chi) * r[x]),Dual:mulD(-chi,r[x]),default:((-chi) * r[x])),g3),default:(((-chi) * r[x]) * g3))) + (_Generic((((di[x] * r2) - ((3.0 * r[x]) * dir)) * g5),Dual:mulD((_Generic((di[x] * r2),Dual:mulD(di[x],r2),default:(di[x] * r2))) - (_Generic(((3.0 * r[x]) * dir),Dual:mulD(_Generic((3.0 * r[x]),Dual:mulD(3.0,r[x]),default:(3.0 * r[x])),dir),default:((3.0 * r[x]) * dir))),g5),default:(((di[x] * r2) - ((3.0 * r[x]) * dir)) * g5)))) - (_Generic(((((5.0 * rqir) * r[x]) - ((2.0 * r2) * qir[x])) * g7),Dual:mulD((_Generic(((5.0 * rqir) * r[x]),Dual:mulD(_Generic((5.0 * rqir),Dual:mulD(5.0,rqir),default:(5.0 * rqir)),r[x]),default:((5.0 * rqir) * r[x]))) - (_Generic(((2.0 * r2) * qir[x]),Dual:mulD(_Generic((2.0 * r2),Dual:mulD(2.0,r2),default:(2.0 * r2)),qir[x]),default:((2.0 * r2) * qir[x]))),g7),default:((((5.0 * rqir) * r[x]) - ((2.0 * r2) * qir[x])) * g7)));
        if (bx)
        {
          bcn[i] += _Generic((((vdi * d[(3 * i) + x]) * elem[g->z[i]].aes_dip_scale) / (2 * sqrtD(g->cn[i] + 1e-12))),Dual:divD(_Generic(((vdi * d[(3 * i) + x]) * elem[g->z[i]].aes_dip_scale),Dual:mulD(_Generic((vdi * d[(3 * i) + x]),Dual:mulD(vdi,d[(_Generic((3 * i),Dual:mulD(3,i),default:(3 * i))) + x]),default:(vdi * d[(3 * i) + x])),elem[g->z[i]].aes_dip_scale),default:((vdi * d[(3 * i) + x]) * elem[g->z[i]].aes_dip_scale)),_Generic((2 * sqrtD(g->cn[i] + 1e-12)),Dual:mulD(2,sqrtD(g->cn[i] + 1e-12)),default:(2 * sqrtD(g->cn[i] + 1e-12)))),default:(((vdi * d[(3 * i) + x]) * elem[g->z[i]].aes_dip_scale) / (2 * sqrtD(g->cn[i] + 1e-12))));
          bcn[j] += _Generic((((vdj * d[(3 * j) + x]) * elem[g->z[j]].aes_dip_scale) / (2 * sqrtD(g->cn[j] + 1e-12))),Dual:divD(_Generic(((vdj * d[(3 * j) + x]) * elem[g->z[j]].aes_dip_scale),Dual:mulD(_Generic((vdj * d[(3 * j) + x]),Dual:mulD(vdj,d[(_Generic((3 * j),Dual:mulD(3,j),default:(3 * j))) + x]),default:(vdj * d[(3 * j) + x])),elem[g->z[j]].aes_dip_scale),default:((vdj * d[(3 * j) + x]) * elem[g->z[j]].aes_dip_scale)),_Generic((2 * sqrtD(g->cn[j] + 1e-12)),Dual:mulD(2,sqrtD(g->cn[j] + 1e-12)),default:(2 * sqrtD(g->cn[j] + 1e-12)))),default:(((vdj * d[(3 * j) + x]) * elem[g->z[j]].aes_dip_scale) / (2 * sqrtD(g->cn[j] + 1e-12))));
        }
        vdip[(_Generic((3 * i),Dual:mulD(3,i),default:(3 * i))) + x] += _Generic((ci * vdi),Dual:mulD(ci,vdi),default:(ci * vdi));
        vdip[(_Generic((3 * j),Dual:mulD(3,j),default:(3 * j))) + x] += _Generic((cj * vdj),Dual:mulD(cj,vdj),default:(cj * vdj));
      }

      for (int c = 0; (creal(c) < creal(6)); ++c)
      {
        Dual vqi = ((_Generic(((chj * rr6[c]) * g5),Dual:mulD(_Generic((chj * rr6[c]),Dual:mulD(chj,rr6[c]),default:(chj * rr6[c])),g5),default:((chj * rr6[c]) * g5))) - (_Generic(((((5.0 * rr6[c]) * djr) - ((2.0 * r2) * rdj[c])) * g7),Dual:mulD((_Generic(((5.0 * rr6[c]) * djr),Dual:mulD(_Generic((5.0 * rr6[c]),Dual:mulD(5.0,rr6[c]),default:(5.0 * rr6[c])),djr),default:((5.0 * rr6[c]) * djr))) - (_Generic(((2.0 * r2) * rdj[c]),Dual:mulD(_Generic((2.0 * r2),Dual:mulD(2.0,r2),default:(2.0 * r2)),rdj[c]),default:((2.0 * r2) * rdj[c]))),g7),default:((((5.0 * rr6[c]) * djr) - ((2.0 * r2) * rdj[c])) * g7)))) + (_Generic((((((35.0 * rr6[c]) * rqjr) - ((20.0 * r2) * rqj[c])) + ((((3.0 * r2) * r2) * w6[c]) * qj_raw[c])) * g9),Dual:mulD(((_Generic(((35.0 * rr6[c]) * rqjr),Dual:mulD(_Generic((35.0 * rr6[c]),Dual:mulD(35.0,rr6[c]),default:(35.0 * rr6[c])),rqjr),default:((35.0 * rr6[c]) * rqjr))) - (_Generic(((20.0 * r2) * rqj[c]),Dual:mulD(_Generic((20.0 * r2),Dual:mulD(20.0,r2),default:(20.0 * r2)),rqj[c]),default:((20.0 * r2) * rqj[c])))) + (_Generic(((((3.0 * r2) * r2) * w6[c]) * qj_raw[c]),Dual:mulD(_Generic((((3.0 * r2) * r2) * w6[c]),Dual:mulD(_Generic(((3.0 * r2) * r2),Dual:mulD(_Generic((3.0 * r2),Dual:mulD(3.0,r2),default:(3.0 * r2)),r2),default:((3.0 * r2) * r2)),w6[c]),default:(((3.0 * r2) * r2) * w6[c])),qj_raw[c]),default:((((3.0 * r2) * r2) * w6[c]) * qj_raw[c]))),g9),default:(((((35.0 * rr6[c]) * rqjr) - ((20.0 * r2) * rqj[c])) + ((((3.0 * r2) * r2) * w6[c]) * qj_raw[c])) * g9)));
        Dual vqj = ((_Generic(((chi * rr6[c]) * g5),Dual:mulD(_Generic((chi * rr6[c]),Dual:mulD(chi,rr6[c]),default:(chi * rr6[c])),g5),default:((chi * rr6[c]) * g5))) + (_Generic(((((5.0 * rr6[c]) * dir) - ((2.0 * r2) * rdi[c])) * g7),Dual:mulD((_Generic(((5.0 * rr6[c]) * dir),Dual:mulD(_Generic((5.0 * rr6[c]),Dual:mulD(5.0,rr6[c]),default:(5.0 * rr6[c])),dir),default:((5.0 * rr6[c]) * dir))) - (_Generic(((2.0 * r2) * rdi[c]),Dual:mulD(_Generic((2.0 * r2),Dual:mulD(2.0,r2),default:(2.0 * r2)),rdi[c]),default:((2.0 * r2) * rdi[c]))),g7),default:((((5.0 * rr6[c]) * dir) - ((2.0 * r2) * rdi[c])) * g7)))) + (_Generic((((((35.0 * rr6[c]) * rqir) - ((20.0 * r2) * rqi[c])) + ((((3.0 * r2) * r2) * w6[c]) * qi[c])) * g9),Dual:mulD(((_Generic(((35.0 * rr6[c]) * rqir),Dual:mulD(_Generic((35.0 * rr6[c]),Dual:mulD(35.0,rr6[c]),default:(35.0 * rr6[c])),rqir),default:((35.0 * rr6[c]) * rqir))) - (_Generic(((20.0 * r2) * rqi[c]),Dual:mulD(_Generic((20.0 * r2),Dual:mulD(20.0,r2),default:(20.0 * r2)),rqi[c]),default:((20.0 * r2) * rqi[c])))) + (_Generic(((((3.0 * r2) * r2) * w6[c]) * qi[c]),Dual:mulD(_Generic((((3.0 * r2) * r2) * w6[c]),Dual:mulD(_Generic(((3.0 * r2) * r2),Dual:mulD(_Generic((3.0 * r2),Dual:mulD(3.0,r2),default:(3.0 * r2)),r2),default:((3.0 * r2) * r2)),w6[c]),default:(((3.0 * r2) * r2) * w6[c])),qi[c]),default:((((3.0 * r2) * r2) * w6[c]) * qi[c]))),g9),default:(((((35.0 * rr6[c]) * rqir) - ((20.0 * r2) * rqi[c])) + ((((3.0 * r2) * r2) * w6[c]) * qi[c])) * g9)));
        vquad[(_Generic((6 * i),Dual:mulD(6,i),default:(6 * i))) + c] += vqi;
        vquad[(_Generic((6 * j),Dual:mulD(6,j),default:(6 * j))) + c] += vqj;
      }

    }

  }

  free(buf);
  return energy;
}

;
Dual dispdual(const Gdual *g, const Dual *q, Dual *v);
typedef struct
{
  Dual inc;
  Dual h;
  Dual iso;
  Dual aesdual;
  Dual x;
  Dual spin;
  Dual dispdual;
  Dual bare;
  Dual total;
} GxEval;
static int gx_eval_state(const Gdual *g, const Dual *P, const Dual *qs, const Dual *qa, const Dual *d, const Dual *quad, Dual *F, GxEval *ev, Dual *vs, Dual *va, Dual *vd, Dual *vq)
{
  int n = g->n;
  int m = g->m;
  int s = g->s;
  size_t mm = _Generic((((size_t) m) * ((size_t) m)),Dual:mulD((size_t) m,(size_t) m),default:(((size_t) m) * ((size_t) m)));
  memset(vs, 0, _Generic((((size_t) s) * (sizeof(Dual))),Dual:mulD((size_t) s,sizeof(Dual)),default:(((size_t) s) * (sizeof(Dual)))));
  memset(va, 0, _Generic((((size_t) n) * (sizeof(Dual))),Dual:mulD((size_t) n,sizeof(Dual)),default:(((size_t) n) * (sizeof(Dual)))));
  memset(vd, 0, _Generic(((((size_t) 3) * ((size_t) n)) * (sizeof(Dual))),Dual:mulD(_Generic((((size_t) 3) * ((size_t) n)),Dual:mulD((size_t) 3,(size_t) n),default:(((size_t) 3) * ((size_t) n))),sizeof(Dual)),default:((((size_t) 3) * ((size_t) n)) * (sizeof(Dual)))));
  memset(vq, 0, _Generic(((((size_t) 6) * ((size_t) n)) * (sizeof(Dual))),Dual:mulD(_Generic((((size_t) 6) * ((size_t) n)),Dual:mulD((size_t) 6,(size_t) n),default:(((size_t) 6) * ((size_t) n))),sizeof(Dual)),default:((((size_t) 6) * ((size_t) n)) * (sizeof(Dual)))));
  memset(F, 0, _Generic((mm * (sizeof(Dual))),Dual:mulD(mm,sizeof(Dual)),default:(mm * (sizeof(Dual)))));
  Dual e_iso = electrodual(g, qs, vs);
  Dual e_x = exchangedual(g, P, qs, F, vs);
  Dual e_aes = aesdual(g, qa, d, quad, va, vd, vq);
  Dual e_disp = dispdual(g, qa, va);
  if ((((!isfiniteD(e_iso)) || (!isfiniteD(e_x))) || (!isfiniteD(e_aes))) || (!isfiniteD(e_disp)))
    return 1;
  Dual e_h = 0.0;
  for (size_t idx = 0; (creal(idx) < creal(mm)); ++idx)
    e_h += _Generic((g->H[idx] * P[idx]),Dual:mulD(g->H[idx],P[idx]),default:(g->H[idx] * P[idx]));

  for (size_t idx = 0; (creal(idx) < creal(mm)); ++idx)
    F[idx] += g->H[idx];

  for (int i = 0; (creal(i) < creal(m)); ++i)
  {
    int si = g->shell[i];
    int ai = g->atom[si];
    Dual vi = vs[si] + va[ai];
    for (int j = 0; (creal(j) < creal(m)); ++j)
    {
      int sj = g->shell[j];
      int aj = g->atom[sj];
      Dual vj = vs[sj] + va[aj];
      size_t ij = (_Generic((((size_t) i) * ((size_t) m)),Dual:mulD((size_t) i,(size_t) m),default:(((size_t) i) * ((size_t) m)))) + ((size_t) j);
      size_t ji = (_Generic((((size_t) j) * ((size_t) m)),Dual:mulD((size_t) j,(size_t) m),default:(((size_t) j) * ((size_t) m)))) + ((size_t) i);
      Dual gij = 0.0;
      Dual gji = 0.0;
      for (int x = 0; (creal(x) < creal(3)); ++x)
      {
        gij += _Generic((vd[(3 * ai) + x] * g->D[(((size_t) x) * mm) + ij]),Dual:mulD(vd[(_Generic((3 * ai),Dual:mulD(3,ai),default:(3 * ai))) + x],g->D[(_Generic((((size_t) x) * mm),Dual:mulD((size_t) x,mm),default:(((size_t) x) * mm))) + ij]),default:(vd[(3 * ai) + x] * g->D[(((size_t) x) * mm) + ij]));
        gji += _Generic((vd[(3 * aj) + x] * g->D[(((size_t) x) * mm) + ji]),Dual:mulD(vd[(_Generic((3 * aj),Dual:mulD(3,aj),default:(3 * aj))) + x],g->D[(_Generic((((size_t) x) * mm),Dual:mulD((size_t) x,mm),default:(((size_t) x) * mm))) + ji]),default:(vd[(3 * aj) + x] * g->D[(((size_t) x) * mm) + ji]));
      }

      for (int c = 0; (creal(c) < creal(6)); ++c)
      {
        gij += _Generic((vq[(6 * ai) + c] * g->Q[(((size_t) c) * mm) + ij]),Dual:mulD(vq[(_Generic((6 * ai),Dual:mulD(6,ai),default:(6 * ai))) + c],g->Q[(_Generic((((size_t) c) * mm),Dual:mulD((size_t) c,mm),default:(((size_t) c) * mm))) + ij]),default:(vq[(6 * ai) + c] * g->Q[(((size_t) c) * mm) + ij]));
        gji += _Generic((vq[(6 * aj) + c] * g->Q[(((size_t) c) * mm) + ji]),Dual:mulD(vq[(_Generic((6 * aj),Dual:mulD(6,aj),default:(6 * aj))) + c],g->Q[(_Generic((((size_t) c) * mm),Dual:mulD((size_t) c,mm),default:(((size_t) c) * mm))) + ji]),default:(vq[(6 * aj) + c] * g->Q[(((size_t) c) * mm) + ji]));
      }

      F[ij] += (_Generic((((-0.5) * (vi + vj)) * g->S[ij]),Dual:mulD(_Generic(((-0.5) * (vi + vj)),Dual:mulD(-0.5,vi + vj),default:((-0.5) * (vi + vj))),g->S[ij]),default:(((-0.5) * (vi + vj)) * g->S[ij]))) - (_Generic((0.5 * (gij + gji)),Dual:mulD(0.5,gij + gji),default:(0.5 * (gij + gji))));
    }

  }

  Dual inc = 0.0;
  for (int a = 0; (creal(a) < creal(n)); ++a)
  {
    int z = g->z[a];
    if (((creal(z) < creal(1))) || ((creal(z) > creal(103))))
      return 1;
    inc += elem[z].increment;
  }

  ev->inc = inc;
  ev->h = e_h;
  ev->iso = e_iso;
  ev->aesdual = e_aes;
  ev->x = e_x;
  ev->spin = 0.0;
  ev->dispdual = e_disp;
  ev->bare = (((e_h + e_iso) + e_aes) + e_x) + e_disp;
  ev->total = inc + ev->bare;
  return 0;
}

;
static int gx_analyze(const Gdual *g, const Dual *P, Dual *qs, Dual *qa, Dual *d, Dual *quad)
{
  int n = g->n;
  int m = g->m;
  int s = g->s;
  size_t mm = _Generic((((size_t) m) * ((size_t) m)),Dual:mulD((size_t) m,(size_t) m),default:(((size_t) m) * ((size_t) m)));
  memset(qs, 0, _Generic((((size_t) s) * (sizeof(Dual))),Dual:mulD((size_t) s,sizeof(Dual)),default:(((size_t) s) * (sizeof(Dual)))));
  memset(d, 0, _Generic(((((size_t) 3) * ((size_t) n)) * (sizeof(Dual))),Dual:mulD(_Generic((((size_t) 3) * ((size_t) n)),Dual:mulD((size_t) 3,(size_t) n),default:(((size_t) 3) * ((size_t) n))),sizeof(Dual)),default:((((size_t) 3) * ((size_t) n)) * (sizeof(Dual)))));
  memset(quad, 0, _Generic(((((size_t) 6) * ((size_t) n)) * (sizeof(Dual))),Dual:mulD(_Generic((((size_t) 6) * ((size_t) n)),Dual:mulD((size_t) 6,(size_t) n),default:(((size_t) 6) * ((size_t) n))),sizeof(Dual)),default:((((size_t) 6) * ((size_t) n)) * (sizeof(Dual)))));
  for (int mu = 0; (creal(mu) < creal(m)); ++mu)
  {
    const Dual *Pr = P + (_Generic((((size_t) mu) * ((size_t) m)),Dual:mulD((size_t) mu,(size_t) m),default:(((size_t) mu) * ((size_t) m))));
    const Dual *Sr = g->S + (_Generic((((size_t) mu) * ((size_t) m)),Dual:mulD((size_t) mu,(size_t) m),default:(((size_t) mu) * ((size_t) m))));
    Dual pop = 0.0;
    for (int nu = 0; (creal(nu) < creal(m)); ++nu)
      pop += _Generic((Pr[nu] * Sr[nu]),Dual:mulD(Pr[nu],Sr[nu]),default:(Pr[nu] * Sr[nu]));

    int sh = g->shell[mu];
    qs[sh] += pop;
    int a = g->atom[sh];
    for (int x = 0; (creal(x) < creal(3)); ++x)
    {
      const Dual *Dr = (g->D + (_Generic((((size_t) x) * mm),Dual:mulD((size_t) x,mm),default:(((size_t) x) * mm)))) + (_Generic((((size_t) mu) * ((size_t) m)),Dual:mulD((size_t) mu,(size_t) m),default:(((size_t) mu) * ((size_t) m))));
      Dual sum = 0.0;
      for (int nu = 0; (creal(nu) < creal(m)); ++nu)
        sum += _Generic((Pr[nu] * Dr[nu]),Dual:mulD(Pr[nu],Dr[nu]),default:(Pr[nu] * Dr[nu]));

      d[(_Generic((3 * a),Dual:mulD(3,a),default:(3 * a))) + x] -= sum;
    }

    for (int c = 0; (creal(c) < creal(6)); ++c)
    {
      const Dual *Qr = (g->Q + (_Generic((((size_t) c) * mm),Dual:mulD((size_t) c,mm),default:(((size_t) c) * mm)))) + (_Generic((((size_t) mu) * ((size_t) m)),Dual:mulD((size_t) mu,(size_t) m),default:(((size_t) mu) * ((size_t) m))));
      Dual sum = 0.0;
      for (int nu = 0; (creal(nu) < creal(m)); ++nu)
        sum += _Generic((Pr[nu] * Qr[nu]),Dual:mulD(Pr[nu],Qr[nu]),default:(Pr[nu] * Qr[nu]));

      quad[(_Generic((6 * a),Dual:mulD(6,a),default:(6 * a))) + c] -= sum;
    }

  }

  for (int t = 0; (creal(t) < creal(s)); ++t)
    qs[t] = elem[g->z[g->atom[t]]].sh[g->loc[t]].refocc - qs[t];

  memset(qa, 0, _Generic((((size_t) n) * (sizeof(Dual))),Dual:mulD((size_t) n,sizeof(Dual)),default:(((size_t) n) * (sizeof(Dual)))));
  for (int t = 0; (creal(t) < creal(s)); ++t)
    qa[g->atom[t]] += qs[t];

  return 0;
}

;
Dual gx_fixeddual(const Gdual *g, const Dual *P, Dual *F, Dual *terms)
{
  if (((((!g) || (!P)) || ((creal(g->n) <= creal(0)))) || ((creal(g->m) <= creal(0)))) || ((creal(g->s) <= creal(0))))
    return NAN;
  int n = g->n;
  int m = g->m;
  int s = g->s;
  size_t mm = _Generic((((size_t) m) * ((size_t) m)),Dual:mulD((size_t) m,(size_t) m),default:(((size_t) m) * ((size_t) m)));
  if ((((((((((!g->z) || (!g->x)) || (!g->atom)) || (!g->loc)) || (!g->ao)) || (!g->shell)) || (!g->S)) || (!g->D)) || (!g->Q)) || (!g->H))
    return NAN;
  Dual *Ftmp = NULL;
  if (!F)
  {
    Ftmp = (Dual *) malloc(_Generic((mm * (sizeof(Dual))),Dual:mulD(mm,sizeof(Dual)),default:(mm * (sizeof(Dual)))));
    if (!Ftmp)
      return NAN;
    F = Ftmp;
  }
  Dual *qs = (Dual *) calloc((size_t) s, sizeof(Dual));
  Dual *qa = (Dual *) calloc((size_t) n, sizeof(Dual));
  Dual *d = (Dual *) calloc(_Generic((((size_t) 3) * ((size_t) n)),Dual:mulD((size_t) 3,(size_t) n),default:(((size_t) 3) * ((size_t) n))), sizeof(Dual));
  Dual *quad = (Dual *) calloc(_Generic((((size_t) 6) * ((size_t) n)),Dual:mulD((size_t) 6,(size_t) n),default:(((size_t) 6) * ((size_t) n))), sizeof(Dual));
  Dual *vs = (Dual *) calloc((size_t) s, sizeof(Dual));
  Dual *va = (Dual *) calloc((size_t) n, sizeof(Dual));
  Dual *vd = (Dual *) calloc(_Generic((((size_t) 3) * ((size_t) n)),Dual:mulD((size_t) 3,(size_t) n),default:(((size_t) 3) * ((size_t) n))), sizeof(Dual));
  Dual *vq = (Dual *) calloc(_Generic((((size_t) 6) * ((size_t) n)),Dual:mulD((size_t) 6,(size_t) n),default:(((size_t) 6) * ((size_t) n))), sizeof(Dual));
  Dual ret = NAN;
  if ((((((((!qs) || (!qa)) || (!d)) || (!quad)) || (!vs)) || (!va)) || (!vd)) || (!vq))
    goto done;
  if (gx_analyze(g, P, qs, qa, d, quad) != 0)
    goto done;
  GxEval ev;
  if (gx_eval_state(g, P, qs, qa, d, quad, F, &ev, vs, va, vd, vq) != 0)
    goto done;
  if (terms)
  {
    terms[0] = ev.inc;
    terms[1] = ev.h;
    terms[2] = ev.iso;
    terms[3] = ev.aesdual;
    terms[4] = ev.x;
    terms[5] = ev.spin;
    terms[6] = ev.dispdual;
    terms[7] = 0.0;
    terms[8] = ev.bare;
    terms[9] = ev.bare;
    terms[10] = ev.total;
    terms[11] = 0.0;
    terms[12] = 0.0;
    terms[13] = 0.0;
    terms[14] = 1.0;
    terms[15] = ev.total;
  }
  ret = ev.total;
  done:
  free(qs);

  free(qa);
  free(d);
  free(quad);
  free(vs);
  free(va);
  free(vd);
  free(vq);
  free(Ftmp);
  return ret;
}

;
