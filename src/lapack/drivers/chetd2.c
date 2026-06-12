#include <blas_reference.h>

extern void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);

FBR_EXPORT void chetd2_(char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau,
                        int *info) {
    int lwork = (*n > 1) ? *n : 1;
    float _Complex work[64] = {0.0F};

    if (lwork > 64) {
        lwork = 64;
    }
    chetrd_(uplo, n, a, lda, d, e, tau, work, &lwork, info);
}