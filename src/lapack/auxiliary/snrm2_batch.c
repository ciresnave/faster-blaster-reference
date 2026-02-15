/* snrm2_batch - Batch Euclidean norm */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void snrm2_batch_(int *n, float *x, int *incx, int *batch_size,
                                float *norms) {
  if (!n || !x || !incx || !batch_size || !norms)
    return;

  int nn = *n, ix = *incx, nbatch = *batch_size;

  // Compute 2-norm for each vector with scaling to avoid overflow
  for (int b = 0; b < nbatch; b++) {
    float scale = 0.0f, ssq = 1.0f;
    int offset = b * nn * ix;

    for (int i = 0; i < nn; i++) {
      float absval = fabsf(x[offset + i * ix]);
      if (absval > 0.0f) {
        if (scale < absval) {
          float ratio = scale / absval;
          ssq = 1.0f + ssq * ratio * ratio;
          scale = absval;
        } else {
          float ratio = absval / scale;
          ssq += ratio * ratio;
        }
      }
    }

    norms[b] = scale * sqrtf(ssq);
  }
}


