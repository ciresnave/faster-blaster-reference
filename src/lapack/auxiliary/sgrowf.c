/* sgrowf - Growth factor calculation float */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void sgrowf_(int *n, float *x, int *incx, float *y, int *incy,
                           float *growth) {
  if (*n <= 0) {
      *growth = 1.0F;
      return;
  }

  int x_start = (*incx < 0) ? (1 - *n) * (*incx) : 0;
  int y_start = (*incy < 0) ? (1 - *n) * (*incy) : 0;
  float norm_x = 0.0F;
  float norm_y = 0.0F;

  for (int i = 0; i < *n; i++) {
      float vx = fabsf(x[x_start + (i * (*incx))]);
      float vy = fabsf(y[y_start + (i * (*incy))]);

      if (vx > norm_x) {
          norm_x = vx;
      }
      if (vy > norm_y) {
          norm_y = vy;
      }
  }

  *growth = (norm_x > 0.0F) ? norm_y / norm_x : 1.0F;
}
