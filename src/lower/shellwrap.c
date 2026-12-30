// SPDX-License-Identifier: LGPL-3.0-or-later
#include "shellwrap.h"
#define integrals gx_integrals_duplicate
#include "int2.c"
#include "shellrev.h"
void gx_shell(const double*r,const Spec*s,int mode,Block*b,double*bars){
 PShell p[2];
 for(int i=0;i<2;i++){
  p[i].l=s[i].l;p[i].nprim=s[i].k;p[i].coef=s[i].c;
  for(int k=0;k<s[i].k;k++)p[i].alpha[k]=s[i].e[k];
 }
 if(!bars)shell_block(r,r+3,p,p+1,mode,b->S,b->D,b->Q);
 else shell_vjp(r,r+3,p,p+1,mode,b->S,b->D,b->Q,bars,bars+3,bars+6,bars+15);
}
// bar of the cross-geometry overlap <chi_mu(R0)|chi_nu(R)> on the ket alone.
void gx_ket(const G*g,const double*w,double*dx,double*dc){
 for(int a=0;a<g->s;a++)for(int b=0;b<g->s;b++){
  PShell u,v;fill_scf_shell(g,a,&u);fill_scf_shell(g,b,&v);
  double A[3]={0},ca[9]={0},S[7][7]={0};
  for(int i=0;i<2*u.l+1;i++)for(int j=0;j<2*v.l+1;j++)S[i][j]=w[(g->ao[a]+i)*g->m+g->ao[b]+j];
  shell_vjp(g->x+3*g->atom[a],g->x+3*g->atom[b],&u,&v,0,S,NULL,NULL,A,dx+3*g->atom[b],ca,dc+9*b);
 }
}
#include "integral_bar.h"
