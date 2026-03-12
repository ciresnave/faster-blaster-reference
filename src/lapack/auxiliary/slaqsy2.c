/**
 * @file slaqsy2.c
 * @brief SLAQSY2 - Equilibrate symmetric matrix (variant)
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaqsy2_(char *uplo, int *n, float *a, int *lda, float *s,
                            float *scond, float *amax, char *equed) {
  if (!a || !s)
    return;

  int nn = *n;
  float thresh = 0.1f;
  float large = 3.4028235e+38f;
  float small = 1.1754944e-38f;

  if (*scond >= thresh && *amax >= small && *amax <= large) {
    *equed = 'N'; // No scaling needed
  } else {
    *equed = 'Y'; // Apply scaling
    int upper = (*uplo == 'U' || *uplo == 'u');

    if (upper) {
      for (int j = 0; j < nn; j++) {
        float sj = s[j];
        for (int i = 0; i <= j; i++) {
          a[i + j * (*lda)] *= s[i] * sj;
        }
      }
    } else {
      for (int j = 0; j < nn; j++) {
        float sj = s[j];
        for (int i = j; i < nn; i++) {
          a[i + j * (*lda)] *= s[i] * sj;
        }
      }
    }
  }
}



