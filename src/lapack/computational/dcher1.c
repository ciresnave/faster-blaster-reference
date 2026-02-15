/* dcher1 - Hermitian rank-1 update: A := alpha*x*x^T + A
 * For symmetric/Hermitian matrices */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>

LAPACK_KERNEL void dcher1_(char *uplo, int *n, double *alpha, double *x, int *incx, double *a,
             int *lda) {
  if (!alpha || !x || !a)
    return;

  int nn = *n;
  int inc = *incx;
  int lda_val = *lda;
  double alph = *alpha;

  if (nn <= 0 || alph == 0.0)
    return;

  int is_upper = (*uplo == 'U' || *uplo == 'u');

  // Perform rank-1 update: A = alpha * x * x^T + A
  for (int j = 0; j < nn; j++) {
    double temp = alph * x[j * inc];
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

