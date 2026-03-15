/* ddot_batch - Batch dot product for double precision vectors */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void ddot_batch_(int *n, double *x, int *incx, int *stride_x,
                               double *y, int *incy, int *stride_y, double *dot,
                               int *batch_size, int *info) {
  int nn = *n, incx_val = *incx, incy_val = *incy;
  int stride_x_val = *stride_x, stride_y_val = *stride_y, batch = *batch_size;
  *info = 0;

  if (nn < 0) {
    *info = -1;
    return;
  }
  if (batch < 0) {
    *info = -9;
    return;
  }

  for (int b = 0; b < batch; b++) {
    double sum = 0.0;
    int ix = b * stride_x_val;
    int iy = b * stride_y_val;

    for (int i = 0; i < nn; i++) {
      sum += x[ix] * y[iy];
      ix += incx_val;
      iy += incy_val;
    }

    dot[b] = sum;
  }
}



