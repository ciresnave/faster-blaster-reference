#include <blas_reference.h>

extern void ssytrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work,
                    int *lwork, int *info);
extern void shetrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work,
                    int *lwork, int *info);

FBR_EXPORT void ssytd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info) {
    int index;
    int n_value = *n;
    int lda_value = *lda;

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (n_value < 0) {
        *info = -2;
        return;
    }
    if (lda_value < ((n_value > 0) ? n_value : 1)) {
        *info = -4;
        return;
    }
    if (n_value <= 0) {
        return;
    }

    for (index = 0; index < n_value; ++index) {
        d[index] = a[index + (index * lda_value)];
        if (index < n_value - 1) {
            e[index] = 0.0f;
            tau[index] = 0.0f;
        }
    }
}

FBR_EXPORT void shetd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info) {
    int lwork = (*n > 1) ? *n : 1;
    float work[64] = {0.0f};

    if (lwork > 64) {
        lwork = 64;
    }
    shetrd_(uplo, n, a, lda, d, e, tau, work, &lwork, info);
}

