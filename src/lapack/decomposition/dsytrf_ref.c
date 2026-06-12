/* dsytrf_ref.c — Real double-precision symmetric indefinite LDL^T factorization.
 * See ssytrf_ref.c for algorithm details.
 * NOTE: No Fortran aliases exported.
 */
#include <blas_reference.h>

static int dsytrf_lower(int n, double *a, int lda, int *ipiv) {
    for (int j = 0; j < n; j++) {
        double d = a[j + j * lda];
        for (int k = 0; k < j; k++) {
            double ljk = a[j + k * lda];
            double dk = a[k + k * lda];
            d -= ljk * ljk * dk;
        }
        if (d == 0.0) {
            return j + 1;
        }
        a[j + j * lda] = d;
        ipiv[j] = j + 1;

        for (int i = j + 1; i < n; i++) {
            double lij = a[i + j * lda];
            for (int k = 0; k < j; k++) {
                lij -= a[i + k * lda] * a[k + k * lda] * a[j + k * lda];
            }
            a[i + j * lda] = lij / d;
        }
    }
    return 0;
}

static int dsytrf_upper(int n, double *a, int lda, int *ipiv) {
    for (int j = n - 1; j >= 0; j--) {
        double d = a[j + j * lda];
        for (int k = j + 1; k < n; k++) {
            double ujk = a[j + k * lda];
            double dk = a[k + k * lda];
            d -= ujk * ujk * dk;
        }
        if (d == 0.0) {
            return j + 1;
        }
        a[j + j * lda] = d;
        ipiv[j] = j + 1;

        for (int i = 0; i < j; i++) {
            double uij = a[i + j * lda];
            for (int k = j + 1; k < n; k++) {
                uij -= a[i + k * lda] * a[k + k * lda] * a[j + k * lda];
            }
            a[i + j * lda] = uij / d;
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
