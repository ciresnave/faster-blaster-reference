#include <math.h>
LAPACK_AUX void slasd4_(int *n, int *i, float *d, float *z, float *delta,
                           float *rho, float *sigma, float *work, int *info) {
  *info = 0;
  *sigma = d[*i - 1];
}


