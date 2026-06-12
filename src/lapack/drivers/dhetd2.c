#include <blas_reference.h>

extern void dhetrd_(const char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work,
                    int *lwork, int *info);

FBR_EXPORT void dhetd2_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, int *info) {
    int lwork = (*n > 1) ? *n : 1;
    double work[64] = {0.0};

    if (lwork > 64) {
        lwork = 64;
    }
    dhetrd_(uplo, n, a, lda, d, e, tau, work, &lwork, info);
}
