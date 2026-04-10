#include <blas_reference.h>

extern void ssytrd_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work, int *lwork,
                    int *info);
extern void shetrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work,
                    int *lwork, int *info);

FBR_EXPORT void ssytd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info) {
    int lwork = (*n > 1) ? *n : 1;
    float work[64] = {0.0f};

    if (lwork > 64) {
        lwork = 64;
    }
    ssytrd_(uplo, n, a, lda, d, e, tau, work, &lwork, info);
}

FBR_EXPORT void shetd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info) {
    int lwork = (*n > 1) ? *n : 1;
    float work[64] = {0.0f};

    if (lwork > 64) {
        lwork = 64;
    }
    shetrd_(uplo, n, a, lda, d, e, tau, work, &lwork, info);
}

