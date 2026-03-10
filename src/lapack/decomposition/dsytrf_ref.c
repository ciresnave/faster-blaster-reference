/* dsytrf_ref.c — Real double-precision symmetric indefinite LDL^T factorization.
 * See ssytrf_ref.c for algorithm details.
 * NOTE: No Fortran aliases exported.
 */
#include <blas_reference.h>

static int dsytrf_lower(int n, double *a, int lda, int *ipiv) {
    for (int j = 0; j < n; j++) {
        double d = a[j * lda + j];
        for (int k = 0; k < j; k++) {
            double ljk = a[j * lda + k];
            double dk = a[k * lda + k];
            d -= ljk * ljk * dk;
        }
        if (d == 0.0) {
            return j + 1;
        }
        a[j * lda + j] = d;
        ipiv[j] = j + 1;

        for (int i = j + 1; i < n; i++) {
            double lij = a[i * lda + j];
            for (int k = 0; k < j; k++) {
                lij -= a[i * lda + k] * a[k * lda + k] * a[j * lda + k];
            }
            a[i * lda + j] = lij / d;
        }
    }
    return 0;
}

static int dsytrf_upper(int n, double *a, int lda, int *ipiv) {
    for (int j = n - 1; j >= 0; j--) {
        double d = a[j * lda + j];
        for (int k = j + 1; k < n; k++) {
            double ujk = a[j * lda + k];
            double dk = a[k * lda + k];
            d -= ujk * ujk * dk;
        }
        if (d == 0.0) {
            return j + 1;
        }
        a[j * lda + j] = d;
        ipiv[j] = j + 1;

        for (int i = 0; i < j; i++) {
            double uij = a[i * lda + j];
            for (int k = j + 1; k < n; k++) {
                uij -= a[i * lda + k] * a[k * lda + k] * a[j * lda + k];
            }
            a[i * lda + j] = uij / d;
        }
    }
    return 0;
}

LAPACK_KERNEL int dsytrf_ref(char uplo, int n, double *a, int lda, int *ipiv) {
    if (n == 0)
        return 0;
    if (uplo == 'L' || uplo == 'l')
        return dsytrf_lower(n, a, lda, ipiv);
    return dsytrf_upper(n, a, lda, ipiv);
}
