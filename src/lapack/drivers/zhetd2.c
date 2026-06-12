#include <blas_reference.h>

extern void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

FBR_EXPORT void zhetd2_(char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tau,
                        int *info) {
    int lwork = (*n > 1) ? *n : 1;
    double _Complex work[64] = {0.0};

    if (lwork > 64) {
        lwork = 64;
    }
    zhetrd_(uplo, n, a, lda, d, e, tau, work, &lwork, info);
}