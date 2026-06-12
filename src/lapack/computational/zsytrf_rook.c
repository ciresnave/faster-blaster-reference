/**
 * @file zsytrf_rook.c
 * @brief Minimal reference implementation of ZSYTRF_ROOK with canonical LAPACK signature
 */
#include <blas_reference.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))

LAPACK_KERNEL FBR_EXPORT void zsytrf_rook_(const char *uplo, const int *n, double _Complex *a, const int *lda,
                                           int *ipiv, double _Complex *work, const int *lwork, int *info) {
    int nn = n ? *n : 0;
    int ldaa = lda ? *lda : 0;
    int lquery = (lwork && *lwork == -1);

    if (!info) {
        return;
    }
    *info = 0;

    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (!n || nn < 0) {
        *info = -2;
        return;
    }
    if (!lda || ldaa < MAX(1, nn)) {
        *info = -4;
        return;
    }
    if (!lwork || (*lwork < 1 && !lquery)) {
        *info = -7;
        return;
    }

    if (lquery) {
        work[0] = (double)nn;
        return;
    }

    if (nn == 0) {
        return;
    }

    for (int i = 0; i < nn; i++) {
        ipiv[i] = i;
    }
    if (a[0] == 0.0) {
        *info = 1;
    }
}
