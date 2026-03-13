/* Equilibrate Cholesky */
#include <blas_reference.h>
#include <string.h>

/* Positive definite matrix equilibration */
LAPACK_KERNEL FBR_EXPORT void spoequ_(const int *n, const float *A, const int *lda, float *s,
             float *scond, float *amax, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

  int n_val = *n;
  int lda_val = *lda;
  *info = 0;
  *amax = 0.0f;

  if (n_val < 0) {
    *info = -1;
    return;
  }
  if (lda_val < (n_val > 1 ? n_val : 1)) {
    *info = -3;
    return;
  }
  if (n_val == 0) {
    *scond = 1.0f;
    return;
  }

  float smin = FLT_MAX;
  float smax = 0.0f;

  for (int i = 0; i < n_val; i++) {
    float aii = A[i + i * lda_val];
    *amax = fmaxf(*amax, aii);
    if (aii <= 0.0f) {
      *info = i + 1;
      return;
    }
    smin = fminf(smin, aii);
    smax = fmaxf(smax, aii);
    s[i] = 1.0f / sqrtf(aii);
  }

  *scond = sqrtf(smin / smax);
}

/* spoequ: no-underscore C alias for Fortran-convention spoequ_ */
FBR_EXPORT void spoequ(const int *n, const float *A, const int *lda, float *s,
             float *scond, float *amax, int *info) {
    spoequ_(n, A, lda, s, scond, amax, info);
}
