// SPDX-License-Identifier: LGPL-3.0-or-later
extern void cblas_dgemm(int,int,int,int,int,int,double,const double*,int,const double*,int,double,double*,int);
static inline void mmul(int n,int t,int u,const double*a,const double*b,double *c,double beta){
 cblas_dgemm(101,111+t,111+u,n,n,n,1.,a,n,b,n,beta,c,n);
}
/* [rhs][row][col] is a column-major m by (rhs*m) packed panel.
   Transposed view computes every X_h B in one BLAS call. */
static inline void wide(int m,int nr,int tr,const double*X,const double*B,double*Y){
 cblas_dgemm(102,111+tr,111,m,nr*m,m,1.,B,m,X,m,0.,Y,m);
}
static inline void flip_panel(int m,int nr,const double*X,double*Y){
 for(int h=0;h<nr;h++)for(int i=0;i<m;i++)for(int j=0;j<m;j++)Y[(h*m+i)*m+j]=X[(h*m+j)*m+i];
}
