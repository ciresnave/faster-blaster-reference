/* scher1 - Hermitian rank-1 update (single precision): A := alpha*x*x^T + A */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void scher1_(char *uplo, int *n, float *alpha, float *x, int *incx, float *a,
             int *lda) {
  if (!alpha || !x || !a)
    return;

  int nn = *n;
  int inc = *incx;
  int lda_val = *lda;
  float alph = *alpha;

  if (nn <= 0 || alph == 0.0f)
    return;

  int is_upper = (*uplo == 'U' || *uplo == 'u');

  for (int j = 0; j < nn; j++) {
    float temp = alph * x[j * inc];
    if (is_upper) {
      for (int i = 0; i <= j; i++) {
        a[i + j * lda_val] += x[i * inc] * temp;
      }
    } else {
      for (int i = j; i < nn; i++) {
        a[i + j * lda_val] += x[i * inc] * temp;
      }
    }
  }
}

