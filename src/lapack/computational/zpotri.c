/* zpotri - Compute inverse of complex Hermitian positive-definite matrix
 *          from its Cholesky factorization (double complex).
 *
 * Algorithm: A^{-1} = (U^H U)^{-1} = U^{-1} U^{-H}   (upper)
 *            A^{-1} = (L L^H)^{-1} = L^{-H} L^{-1}    (lower)
 *
 * Step 1: ZTRTRI — invert the triangular Cholesky factor in-place
 * Step 2: ZLAUUM — form the product U^{-1}*U^{-H} or L^{-H}*L^{-1}
 */
#include <blas_reference.h>

extern void ztrtri_(const char *uplo, const char *diag, int *n, double _Complex *a, int *lda, int *info);
extern void zlauum_(char *uplo, int *n, double _Complex *a, int *lda, int *info);

LAPACK_KERNEL FBR_EXPORT void zpotri_(const char *uplo, int *n, double _Complex *a, int *lda, int *info) {
    *info = 0;
    if (*n <= 0)
        return;

    /* Step 1: Invert the triangular factor in-place */
    char diag = 'N';
    ztrtri_(uplo, &diag, n, a, lda, info);
    if (*info != 0)
        return;

    /* Step 2: Form A^{-1} = U^{-1}*U^{-H}  or  L^{-H}*L^{-1} */
    char uplo_mut = *uplo;
    zlauum_(&uplo_mut, n, a, lda, info);
}
