/* snorm_batch - Batch infinity norm */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void snorm_batch_(int *n, float *x, int *incx, int *batch_size,
                                float *norms) {
  if (!n || !x || !incx || !batch_size || !norms)
    return;

  int nn = *n, ix = *incx, nbatch = *batch_size;

  // Compute max absolute value for each vector
  for (int b = 0; b < nbatch; b++) {
    float maxval = 0.0f;
    int offset = b * nn * ix;

    for (int i = 0; i < nn; i++) {
      float absval = fabsf(x[offset + i * ix]);
      if (absval > maxval)
        maxval = absval;
    }

    norms[b] = maxval;
  }
}


