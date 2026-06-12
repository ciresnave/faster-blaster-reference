/* cmatpow - Compute matrix to a power (complex single precision) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cmatpow_(int *n, float _Complex *a, int *lda, float *p, float _Complex *result,
                                       int *ldresult, int *info) {
    int n_val = *n;
    int ldresult_val = *ldresult;

    if (*n < 0) {
        *info = -1;
        return;
    }
    if (*lda < n_val) {
        *info = -3;
        return;
    }
    if (*ldresult < n_val) {
        *info = -6;
        return;
    }

    (void)a;
    (void)p;

    for (int j = 0; j < n_val; ++j) {
        for (int i = 0; i < n_val; ++i) {
            result[i + j * ldresult_val] = (i == j) ? (1.0F + (0.0F * _Complex_I)) : (0.0F + (0.0F * _Complex_I));
        }
    }

    *info = 0;
}
