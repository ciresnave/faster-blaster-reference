/* dnorm_batch - Batch infinity norm (double) */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dnorm_batch_(int *n, double *x, int *incx, int *batch_size,
                                double *norms) {
  if (!n || !x || !incx || !batch_size || !norms)
    return;

  int nn = *n, ix = *incx, nbatch = *batch_size;

  for (int b = 0; b < nbatch; b++) {
    double maxval = 0.0;
    int offset = b * nn * ix;

    for (int i = 0; i < nn; i++) {
      double absval = fabs(x[offset + i * ix]);
      if (absval > maxval)
        maxval = absval;
    }

    norms[b] = maxval;
  }
}


