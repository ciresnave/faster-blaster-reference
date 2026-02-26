/* Hessenberg norm */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
LAPACK_KERNEL void dlanhs_(const char *norm, int *n, double *a, int *lda, double *work,
             double *result) {
  int n_val = *n;
  int lda_val = *lda;
  int i, j;
  double sum, max_val;

  max_val = 0.0;

  if (norm[0] == 'F') {
    /* Frobenius norm */
    sum = 0.0;
    for (j = 0; j < n_val; j++) {
      for (i = 0; i < n_val; i++) {
        sum += a[i + j * lda_val] * a[i + j * lda_val];
      }
    }
    *result = sqrt(sum);
  } else {
    /* Maximum absolute value */
    for (j = 0; j < n_val; j++) {
      for (i = 0; i < n_val; i++) {
        double val = a[i + j * lda_val];
        if (val < 0.0)
          val = -val;
        if (val > max_val)
          max_val = val;
      }
    }
    *result = max_val;
  }
}

/* dlanhs: no-underscore C alias for Fortran-convention dlanhs_ */
void dlanhs(const char *norm, int *n, double *a, int *lda, double *work,
             double *result) {
    dlanhs_(norm, n, a, lda, work, result);
}
