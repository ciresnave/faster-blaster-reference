/* zsytrf_ref.c — Complex double-precision symmetric indefinite LDL^T factorization.
 * A = L * D * L^T  (complex symmetric, NOT Hermitian — no conjugates).
 * NOTE: No Fortran aliases exported.
 */
#include <blas_reference.h>

typedef double _Complex dc;

static int zsytrf_lower(int n, dc *a, int lda, int *ipiv) {
    for (int j = 0; j < n; j++) {
        dc d = a[j + (j * lda)];
        for (int k = 0; k < j; k++) {
            dc ljk = a[j + (k * lda)];
            dc dk = a[k + (k * lda)];
            d -= ljk * ljk * dk;
        }
        if (d == 0) {
            return j + 1;
        }
        a[j + (j * lda)] = d;
        ipiv[j] = j + 1;

        for (int i = j + 1; i < n; i++) {
            dc lij = a[i + (j * lda)];
            for (int k = 0; k < j; k++) {
                lij -= a[i + (k * lda)] * a[k + (k * lda)] * a[j + (k * lda)];
            }
            a[i + (j * lda)] = lij / d;
        }
    }
    return 0;
}

static int zsytrf_upper(int n, dc *a, int lda, int *ipiv) {
    for (int j = n - 1; j >= 0; j--) {
        dc d = a[j + (j * lda)];
        for (int k = j + 1; k < n; k++) {
            dc ujk = a[j + (k * lda)];
            dc dk = a[k + (k * lda)];
            d -= ujk * ujk * dk;
        }
        if (d == 0) {
            return j + 1;
        }
        a[j + (j * lda)] = d;
        ipiv[j] = j + 1;

        for (int i = 0; i < j; i++) {
            dc uij = a[i + (j * lda)];
            for (int k = j + 1; k < n; k++) {
                uij -= a[i + (k * lda)] * a[k + (k * lda)] * a[j + (k * lda)];
            }
            a[i + (j * lda)] = uij / d;
        }
    }
    return 0;
}

LAPACK_KERNEL int zsytrf_ref(char uplo, int n, dc *a, int lda, int *ipiv) {
    if (n == 0)
        return 0;
    if (uplo == 'L' || uplo == 'l')
        return zsytrf_lower(n, a, lda, ipiv);
    return zsytrf_upper(n, a, lda, ipiv);
}
