#include <blas_reference.h>

extern void strtri_(const char *uplo, const char *diag, const int *n, float *A, const int *lda, int *info);
extern void slauum_(char *uplo, int *n, float *a, int *lda, int *info);

LAPACK_KERNEL FBR_EXPORT void spotri_(const char *uplo, const int *n, float *A, const int *lda,
             int *info) {
    if (!n || !lda || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    int n_val = *n;
    int lda_val = *lda;

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (lda_val < ((n_val > 1) ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (n_val == 0 || !A) {
        return;
    }

  /* Step 1: Invert the triangular factor in-place */
  char diag = 'N';
  strtri_(uplo, &diag, n, A, lda, info);
  if (*info != 0)
      return;

  /* Step 2: Form A^{-1} = U^{-1}*U^{-T}  or  L^{-T}*L^{-1} */
  char uplo_mut = *uplo;
  int n_mut = *n, lda_mut = *lda;
  slauum_(&uplo_mut, &n_mut, A, &lda_mut, info);
}
