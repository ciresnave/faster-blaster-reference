/* dasum_batch - Batch absolute sum (double) */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dasum_batch_(int *n, double *x, int *incx, int *batch_size,
                                double *sums) {
  if (!n || !x || !incx || !batch_size || !sums)
    return;

  int nn = *n, ix = *incx, nbatch = *batch_size;

  for (int b = 0; b < nbatch; b++) {
    double sum = 0.0;
    int offset = b * nn * ix;

    for (int i = 0; i < nn; i++) {
      sum += fabs(x[offset + i * ix]);
    }

    sums[b] = sum;
  }
}


