/**
 * @file dlaqsy2.c
 * @brief DLAQSY2 - Symmetric equilibration (double)
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaqsy2_(char *uplo, int *n, double *a, int *lda, double *s,
                            double *scond, double *amax, char *equed) {
  if (!a || !s)
    return;

  int nn = *n;
  double thresh = 0.1;
  double large = 1.7976931348623157e+308;
  double small = 2.2250738585072014e-308;

  if (*scond >= thresh && *amax >= small && *amax <= large) {
    *equed = 'N';
  } else {
    *equed = 'Y';
    int upper = (*uplo == 'U' || *uplo == 'u');

    if (upper) {
      for (int j = 0; j < nn; j++) {
        double sj = s[j];
        for (int i = 0; i <= j; i++) {
          a[i + j * (*lda)] *= s[i] * sj;
        }
      }
    } else {
      for (int j = 0; j < nn; j++) {
        double sj = s[j];
        for (int i = j; i < nn; i++) {
          a[i + j * (*lda)] *= s[i] * sj;
        }
      }
    }
  }
}



