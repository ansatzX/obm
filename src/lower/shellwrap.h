// SPDX-License-Identifier: LGPL-3.0-or-later
typedef struct {int l,k;double e[9],c[9];} Spec;
typedef struct {double S[7][7],D[3][7][7],Q[6][7][7];} Block;
void gx_shell(const double*r,const Spec*s,int mode,Block*b,double*bars);
