/* sdot_batch - Compute batch of dot products */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void sdot_batch_(int *n, float *x, int *incx, float *y, int *incy,
                               int *batch_size, float *dots) {
  if (!x || !y || !dots)
    return;
  if (*n <= 0 || *batch_size <= 0)
    return;

  int nn = *n, incxx = *incx, incyy = *incy, bs = *batch_size;

  for (int b = 0; b < bs; b++) {
    float sum = 0.0f;
    int x_offset = b * nn * incxx;
    int y_offset = b * nn * incyy;

    for (int i = 0; i < nn; i++) {
      sum += x[x_offset + i * incxx] * y[y_offset + i * incyy];
    }
    dots[b] = sum;
  }
}



