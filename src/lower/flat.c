// SPDX-License-Identifier: LGPL-3.0-or-later
#include "gx.h"
#include "libgxtb.h"
extern int gx_deriv(const G*,double,const double*,const double*,const double*,double*);
int gx_size(int32_t n,const int32_t*z,int32_t*d){
 if(n<1||!z||!d||n>46340)return -1;
 d[0]=d[1]=d[2]=0;
 for(int i=0;i<n;i++){
  if(z[i]<1||z[i]>103)return -1;
  const El*a=elem+z[i];
  d[0]+=a->ns;
  for(int j=0;j<a->ns;j++){d[1]+=2*a->sh[j].l+1;d[2]+=a->sh[j].ng;}
 }
 return d[1]>16383?-1:0;
}
#define COPY(dst,src,num) do{if(dst)memcpy(dst,src,(num)*sizeof(double));}while(0)
int gx_run(int32_t n,const int32_t*z,const double*x,double charge,double temp,int32_t basis_only,
 int32_t*shell_atom,int32_t*shell_l,int32_t*shell_nprim,int32_t*shell_prim_offset,
 double*prim_exp,double*prim_coeff,double*q,double*cn,double*S,double*D,double*Q,double*H,
 double*energy,double*C,double*eps,double*occ,double*terms,double*grad){
 int d[3];if(gx_size(n,z,d)||!x||!isfinite(charge)||!isfinite(temp)||temp<0)return -1;
 for(int i=0;i<3*n;i++)if(!isfinite(x[i]))return -1;
 int s=d[0],m=d[1],rc=-2;
 size_t mm=(size_t)m*m;
 int *a=calloc(3*s+1+m,sizeof(int));
 double*b=calloc(3*n+18*s+12*mm+2*m,sizeof(double));
 if(!a||!b)goto end;
 double*o=b+3*n,*v=o+18*s,*moc=v+11*mm,*e=moc+mm,*f=e+m;
 G g={n,m,s,z,x,a,a+s,a+2*s,a+3*s+1,b,b+n,b+2*n,o,o+9*s,v,v+mm,v+4*mm,v+10*mm};
 int t=0,p=0,u=0;
 for(int i=0;i<n;i++)for(int j=0;j<elem[z[i]].ns;j++,t++){
  const Sh*h=&elem[z[i]].sh[j];
  g.atom[t]=i;g.loc[t]=j;g.ao[t]=u;
  if(shell_atom)shell_atom[t]=i;
  if(shell_l)shell_l[t]=h->l;
  if(shell_nprim)shell_nprim[t]=h->ng;
  if(shell_prim_offset)shell_prim_offset[t]=p;
  for(int k=0;k<h->ng;k++,p++)if(prim_exp)prim_exp[p]=h->exp[k];
  for(int k=0;k<2*h->l+1;k++)g.shell[u++]=t;
 }
 g.ao[s]=u;
 if(basis(&g,charge)||integrals(&g))goto end;
 if(prim_coeff)for(int j=0,k=0;j<s;j++)for(int l=0;l<SHELL((&g),j).ng;l++)prim_coeff[k++]=o[9*j+l];
 COPY(q,g.q,n);COPY(cn,g.cn,n);COPY(S,g.S,mm);COPY(D,g.D,3*mm);COPY(Q,g.Q,6*mm);COPY(H,g.H,mm);
 if(basis_only){rc=0;goto end;}
 rc=scf(&g,charge,temp,energy,moc,e,f,terms);
 if(!rc){COPY(C,moc,mm);COPY(eps,e,m);COPY(occ,f,m);
  if(grad&&gx_deriv(&g,charge,moc,e,f,grad))rc=-3;}
end:free(a);free(b);return rc;
}
