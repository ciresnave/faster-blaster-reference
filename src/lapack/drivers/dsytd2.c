#include <blas_reference.h>

extern void dsytrd_(const char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work,
                    int *lwork, int *info);

FBR_EXPORT void dsytd2_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, int *info) {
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
            e[index] = 0.0;
            tau[index] = 0.0;
        }
    }
}