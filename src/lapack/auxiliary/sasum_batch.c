/* sasum_batch - Batch absolute sum */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void sasum_batch_(int *n, float *x, int *incx, int *batch_size,
                                float *sums) {
  if (!n || !x || !incx || !batch_size || !sums)
    return;

  int nn = *n, ix = *incx, nbatch = *batch_size;

  // Compute sum of absolute values for each vector in batch
  for (int b = 0; b < nbatch; b++) {
    float sum = 0.0f;
    int offset = b * nn * ix;

    for (int i = 0; i < nn; i++) {
      sum += fabsf(x[offset + i * ix]);
    }

    sums[b] = sum;
  }
}


