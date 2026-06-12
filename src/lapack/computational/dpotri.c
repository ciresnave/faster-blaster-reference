#include <blas_reference.h>

extern void dtrtri_(const char *uplo, const char *diag, const int *n, double *A, const int *lda, int *info);
extern void dlauum_(char *uplo, int *n, double *a, int *lda, int *info);

LAPACK_KERNEL FBR_EXPORT void dpotri_(const char *uplo, const int *n, double *A, const int *lda,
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

  char diag = 'N';
  dtrtri_(uplo, &diag, n, A, lda, info);
  if (*info != 0)
      return;

  char uplo_mut = *uplo;
  int n_mut = *n, lda_mut = *lda;
  dlauum_(&uplo_mut, &n_mut, A, &lda_mut, info);
}
