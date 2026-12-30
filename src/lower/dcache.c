// SPDX-License-Identifier: LGPL-3.0-or-later
// Geometry-only dispersion coefficients persist within one SCF call.
#include "gx.h"
#include "response.h"
#include "d4.inc"
static _Thread_local double *tab;
void dcache(const G*g){
 if(!g){free(tab);tab=NULL;return;}
 int n=g->n;
 tab=calloc(n*n+2,sizeof(double));
}
static void mix(int a,int b,double cn,double *p){
 double w[7]={0},norm=0;int best=0;
 for(int j=0;j<7;j++){
  if(!ngw[a][j])continue;
  if(cnr[7*a+j]>cnr[7*a+best])best=j;
  double x=cn-cnr[7*a+j],v=wf[103*b+a]*x*x;
  for(int k=1;k<=ngw[a][j];k++)w[j]+=exp(-k*v);
  norm+=w[j];
 }
 if(norm<1e-300){memcpy(p,pol[a][best],23*sizeof(double));return;}
 for(int l=0;l<23;l++){p[l]=0;for(int j=0;j<7;j++)p[l]+=w[j]*pol[a][j][l]/norm;}
}
double d4parts(const G*g,const double*q,double*va,double*atm){
 int n=g->n;
 double *buf=calloc(2*n*n+4*n,sizeof(double));if(!buf)return NAN;
 double *r=buf,*b=r+n*n,*cn=b+n*n,*s=cn+n,*ds=s+n,*s0=ds+n;
 int cached=tab&&tab[n*n]!=0;
 for(int i=0;i<n;i++){
  int a=g->z[i]-1;
  double t=tanh(th[a][2]*q[i]+th[a][3]);
  s[i]=th[a][0]+th[a][1]*t;ds[i]=th[a][1]*th[a][2]*(1-t*t);s0[i]=th[a][0]+th[a][1]*tanh(th[a][3]);
  if(cached)continue;
  for(int j=0;j<i;j++){
   double x=dist(g->x,i,j),u=rc[a]+rc[g->z[j]-1];
   r[i*n+j]=x;
   if(x<=D4_CN_CUTOFF){double h=.5*(1+erf(-D4_CN_EXP*(x-u)/u));cn[i]+=h;cn[j]+=h;}
  }
 }
 double e=0,h=0;
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
  double x=r[i*n+j],v;if(cached){v=tab[i*n+j];}else{if(x>D4_CUTOFF)continue;
  int a=g->z[i]-1,c=g->z[j]-1;
  double p[23],l[23],k=0;
  mix(a,c,cn[i],p);mix(c,a,cn[j],l);
  for(int f=0;f<23;f++)k+=p[f]*l[f];
  double d=x+D4_A2*.5*(1+erf(-D4_STEEPNESS*(x-D4_A1*sqrt(3*rr[a]*rr[c]))));
  v=D4_S6*k/pow(d,6);if(tab)tab[i*n+j]=v;}
  if(capture){
   double u=-v*ds[i]*ds[j];capture->atom[i*n+j]+=u;capture->atom[j*n+i]+=u;
   for(int h=0;h<2;h++){int k=h?i:j,z=g->z[k]-1;
   capture->atom[k*n+k]+=2*v*ds[k]*th[z][2]*tanh(th[z][2]*q[k]+th[z][3])*s[h?j:i];}}
  e-=v*s[i]*s[j];va[i]-=v*ds[i]*s[j];va[j]-=v*ds[j]*s[i];
  if(!cached&&x<=D4_ATM_CUTOFF)b[i*n+j]=sqrt(fabs(v*s0[i]*s0[j]));
 }
 if(cached)h=tab[n*n+1];else for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){
  double m=b[i*n+j]*b[i*n+k]*b[j*n+k];if(!m)continue;
  double x=r[i*n+j]*r[i*n+j],y=r[i*n+k]*r[i*n+k],z=r[j*n+k]*r[j*n+k];
  h+=D4_S9*m*(1+3*(x+y-z)*(x+z-y)*(y+z-x)/(8*x*y*z));
 }
 if(tab){tab[n*n]=1;tab[n*n+1]=h;}free(buf);if(atm)*atm=h;return e+h;
}
double disp(const G*g,const double*q,double*v){return d4parts(g,q,v,NULL);}
