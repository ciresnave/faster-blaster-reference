/* dnrm2_batch - Batch Euclidean norm (double) */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dnrm2_batch_(int *n, double *x, int *incx, int *batch_size,
                                double *norms) {
  if (!n || !x || !incx || !batch_size || !norms)
    return;

  int nn = *n, ix = *incx, nbatch = *batch_size;

  for (int b = 0; b < nbatch; b++) {
    double scale = 0.0, ssq = 1.0;
    int offset = b * nn * ix;

    for (int i = 0; i < nn; i++) {
      double absval = fabs(x[offset + i * ix]);
      if (absval > 0.0) {
        if (scale < absval) {
          double ratio = scale / absval;
          ssq = 1.0 + ssq * ratio * ratio;
          scale = absval;
        } else {
          double ratio = absval / scale;
          ssq += ratio * ratio;
        }
      }
    }

    norms[b] = scale * sqrt(ssq);
  }
}


