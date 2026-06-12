/**
 * @file chetrf_rook.c
 * @brief Minimal reference implementation of CHETRF_ROOK with canonical LAPACK signature
 */
#include <blas_reference.h>

extern void chetrf_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float _Complex *work, int *lwork,
                    int *info);

LAPACK_KERNEL FBR_EXPORT void chetrf_rook_(const char *uplo, const int *n, float _Complex *a, const int *lda, int *ipiv,
                                           float _Complex *work, const int *lwork, int *info) {
    char uplo_local;
    int n_local;
    int lda_local;
    int lwork_local;

    if (!info) {
        return;
    }

    if (!uplo || !n || !lda || !lwork) {
        *info = (!uplo) ? -1 : (!n ? -2 : (!lda ? -4 : -7));
        return;
    }

    uplo_local = *uplo;
    n_local = *n;
    lda_local = *lda;
    lwork_local = *lwork;
    chetrf_(&uplo_local, &n_local, a, &lda_local, ipiv, work, &lwork_local, info);
}
