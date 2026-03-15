/**
 * @file slaqge2.c
 * @brief SLAQGE2 - Equilibrate general matrix (improved variant)
 * Similar to SLAQGE but with refined algorithm
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaqge2_(int *m, int *n, float *a, int *lda, float *r,
                            float *c, float *rowcnd, float *colcnd, float *amax,
                            char *equed) {
  if (!a || !r || !c)
    return;

  int mm = *m;
  int nn = *n;
  float thresh = 0.1f;
  float large = 3.4028235e+38f;
  float small = 1.1754944e-38f;

  // Determine equilibration type
  if (*rowcnd >= thresh && *amax >= small && *amax <= large) {
    if (*colcnd >= thresh) {
      *equed = 'N'; // No equilibration needed
    } else {
      *equed = 'C'; // Column scaling only
      for (int j = 0; j < nn; j++) {
        float cj = c[j];
        for (int i = 0; i < mm; i++) {
          a[i + j * (*lda)] *= cj;
        }
      }
    }
  } else if (*colcnd >= thresh) {
    *equed = 'R'; // Row scaling only
    for (int i = 0; i < mm; i++) {
      float ri = r[i];
      for (int j = 0; j < nn; j++) {
        a[i + j * (*lda)] *= ri;
      }
    }
  } else {
    *equed = 'B'; // Both row and column scaling
    for (int j = 0; j < nn; j++) {
      float cj = c[j];
      for (int i = 0; i < mm; i++) {
        a[i + j * (*lda)] *= r[i] * cj;
      }
    }
  }
}



