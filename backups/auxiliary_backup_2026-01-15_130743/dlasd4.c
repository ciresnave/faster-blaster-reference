#include <math.h>
LAPACK_AUX void dlasd4_(int *n, int *i, double *d, double *z, double *delta,
                           double *rho, double *sigma, double *work,
                           int *info) {
  *info = 0;
  *sigma = d[*i - 1];
}


