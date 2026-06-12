#include <blas_reference.h>

extern void csytri_(char *uplo, int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work,
                    int *info);
/* CSYTRI2 - Compute inverse using complex symmetric factorization (2 with lwork).
   const int *ipiv matches header. */
LAPACK_KERNEL FBR_EXPORT void csytri2_(char *uplo, int *n, float _Complex *a, int *lda,
    const int *ipiv, float _Complex *work, int *lwork, int *info) {
    if (!info || !n || !lwork) return;
    *info = 0;
    if (*lwork == -1) {
        if (work) {
            work[0] = (float _Complex)((*n > 0) ? *n : 1);
        }
        return;
    }
    if (*lwork < ((*n > 0) ? *n : 1)) {
        *info = -7;
        return;
    }

    csytri_(uplo, n, a, lda, ipiv, work, info);
}
