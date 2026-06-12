/* dgrowf - Double precision growth factor */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dgrowf_(int *n, double *x, int *incx, double *y, int *incy,
                           double *growth) {
  if (*n <= 0) {
    *growth = 1.0;
    return;
  }

  int x_start = (*incx < 0) ? (1 - *n) * (*incx) : 0;
  int y_start = (*incy < 0) ? (1 - *n) * (*incy) : 0;
  double norm_x = 0.0;
  double norm_y = 0.0;

  for (int i = 0; i < *n; i++) {
      double vx = fabs(x[x_start + (i * (*incx))]);
      double vy = fabs(y[y_start + (i * (*incy))]);

      if (vx > norm_x) {
          norm_x = vx;
      }
      if (vy > norm_y) {
          norm_y = vy;
      }
  }

  *growth = (norm_x > 0.0) ? norm_y / norm_x : 1.0;
}
