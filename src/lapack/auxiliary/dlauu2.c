#include <string.h>
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlauu2_(char *uplo, int *n, double *a, int *lda, int *info) {
    int nn = *n;
    int ldav = *lda;

    *info = 0;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (ldav < ((nn > 0) ? nn : 1)) {
        *info = -4;
        return;
    }

    if (nn == 0)
        return;

    if (*uplo == 'U' || *uplo == 'u') {
        /* Compute U * U^T, store result in upper triangle */
        for (int i = 0; i < nn; i++) {
            double aii = a[i + i * ldav];
            double sum = aii * aii;
            for (int k = i + 1; k < nn; k++) {
                sum += a[i + k * ldav] * a[i + k * ldav];
            }
            a[i + i * ldav] = sum;
            for (int j = 0; j < i; j++) {
                sum = aii * a[j + i * ldav];
                for (int k = i + 1; k < nn; k++) {
                    sum += a[j + k * ldav] * a[i + k * ldav];
                }
                a[j + i * ldav] = sum;
            }
        }
    } else {
        /* Compute L^T * L, store result in lower triangle */
        for (int i = 0; i < nn; i++) {
            double aii = a[i + i * ldav];
            double sum = aii * aii;
            for (int k = i + 1; k < nn; k++) {
                sum += a[k + i * ldav] * a[k + i * ldav];
            }
            a[i + i * ldav] = sum;
            for (int j = 0; j < i; j++) {
                sum = aii * a[i + j * ldav];
                for (int k = i + 1; k < nn; k++) {
                    sum += a[k + j * ldav] * a[k + i * ldav];
                }
                a[i + j * ldav] = sum;
            }
        }
    }
}
