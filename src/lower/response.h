#ifndef RESPONSE_H
#define RESPONSE_H
#include "gx.h"
typedef struct {
  double *a, *b, *ps, *sps, *q, *es, *atom, *gk, *work;
  int *first,*row,*col;
} Response;
extern _Thread_local Response *capture;
extern _Thread_local const double *aes_kernel;
void release_response(void);
#endif
