#ifndef GX_H
#define GX_H
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#define PI 3.14159265358979323846
typedef struct {int l,ng;double exp[9],co[9],env[9],level,kcn,shpoly,shpoly2,shpoly4,h0_exp_scale,refocc,zeffsh,ipea,lgam,lgam_fx,avg_exp_fx;} Sh;
typedef struct {int ns,na,al[4];double ae[4],av[4];Sh sh[4];double increment,k1,k2,k3,kq,k1_h0_scale,k2_h0_scale,k3_h0_scale,kq_h0_scale,cn_rcov,cn_avg,h0_rad,h0_aniso_scale,h0_diat_scale_sig,h0_diat_scale_pi,h0_diat_scale_del,rvdw_scale,zeff,arep,rep_cn,rep_q,rep_roffset,rep_k1,rep_short,xbond,ipea_cn,gam,gam_cn,gam3,gam4,dkernel,qkernel,mprad,mpvcn,aes_dip_scale,aes_quad_scale,wll_scale,cscale,crad,en;} El;
extern const double VDW_RAD_PACKED[];
#include "parameters.h"
static inline double vd(int a,int b){int m=a>b?a:b;return VDW_RAD_PACKED[m*(m-1)/2+(a+b-m)-1];}
static inline double dist(const double*x,int i,int j){double r=0;for(int k=0;k<3;k++){double d=x[3*i+k]-x[3*j+k];r+=d*d;}return sqrt(r);}
typedef struct {int n,m,s;const int*z;const double*x;int *atom,*loc,*ao,*shell;double *q,*cn,*bc,*co,*hc,*S,*D,*Q,*H;} G;
/* row major bohr, n atoms m AO s shells. atom[t] atom of shell t, loc[t] local shell index, ao[t] first AO, shell[i] shell of AO i. q EEQ,cn gxtb,bc basis CN. co,hc [s*9] coefficients on normalized primitives normalized contraction, H0 exps multiply h0_exp_scale. D[3*m*m],Q[6*m*m] moments relative to row center x,y,z and xx,xy,yy,xz,yz,zz traceless. */
#define SH(g,t) ((g)->z[(g)->atom[t]])
#define SHELL(g,t) (elem[SH(g,t)].sh[(g)->loc[t]])
int basis(G*g,double charge);
int integrals(G*g);
double disp(const G*g,const double*qa,double*va);
double electro(const G*g,const double*qs,double*vs);
double aes(const G*g,const double*qa,const double*d,const double*quad,double*va,double*vdip,double*vquad);
double exchange(const G*g,const double*P,const double*qs,double*F,double*vs);
int scf(G*g,double charge,double temp,double*energy,double*C,double*eps,double*occ,double*terms);
#endif
