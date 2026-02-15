/* scher2 - Hermitian rank-2 update: A := alpha*x*y^T + alpha*y*x^T + A */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void scher2_(char *uplo, int *n, float *alpha, float *x, int *incx, float *y,
             int *incy, float *a, int *lda) {
  if (!alpha || !x || !y || !a)
    return;

  int nn = *n;
  int incx_val = *incx;
  int incy_val = *incy;
  int lda_val = *lda;
  float alph = *alpha;

  if (nn <= 0 || alph == 0.0f)
    return;

  int is_upper = (*uplo == 'U' || *uplo == 'u');

  // Perform rank-2 update: A = alpha*(x*y^T + y*x^T) + A
  for (int j = 0; j < nn; j++) {
    float temp1 = alph * y[j * incy_val];
    float temp2 = alph * x[j * incx_val];
    if (is_upper) {
      for (int i = 0; i <= j; i++) {
        a[i + j * lda_val] += x[i * incx_val] * temp1 + y[i * incy_val] * temp2;
      }
    } else {
      for (int i = j; i < nn; i++) {
        a[i + j * lda_val] += x[i * incx_val] * temp1 + y[i * incy_val] * temp2;
      }
    }
  }
}

