/* cpotri - Compute inverse of complex Hermitian positive-definite matrix
 *          from its Cholesky factorization (float complex).
 *
 * Algorithm: A^{-1} = (U^H U)^{-1} = U^{-1} U^{-H}   (upper)
 *            A^{-1} = (L L^H)^{-1} = L^{-H} L^{-1}    (lower)
 *
 * Step 1: CTRTRI — invert the triangular Cholesky factor in-place
 * Step 2: CLAUUM — form the product U^{-1}*U^{-H} or L^{-H}*L^{-1}
 */
#include <blas_reference.h>

extern void ctrtri_(const char *uplo, const char *diag, int *n, float _Complex *a, int *lda, int *info);
extern void clauum_(char *uplo, int *n, float _Complex *a, int *lda, int *info);

LAPACK_KERNEL FBR_EXPORT void cpotri_(const char *uplo, int *n, float _Complex *a, int *lda, int *info) {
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
    if (n_val == 0 || !a) {
        return;
    }

    /* Step 1: Invert the triangular factor in-place */
    char diag = 'N';
    ctrtri_(uplo, &diag, n, a, lda, info);
    if (*info != 0)
        return;

    /* Step 2: Form A^{-1} = U^{-1}*U^{-H}  or  L^{-H}*L^{-1} */
    char uplo_mut = *uplo;
    clauum_(&uplo_mut, n, a, lda, info);
}
