/* slarog - Givens rotation generator */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarog_(float *x, float *y, float *c, float *s) {
  float r = sqrtf((*x) * (*x) + (*y) * (*y));
  if (r == 0.0f) {
    *c = 1.0f;
    *s = 0.0f;
  } else {
    *c = (*x) / r;
    *s = (*y) / r;
  }
}


