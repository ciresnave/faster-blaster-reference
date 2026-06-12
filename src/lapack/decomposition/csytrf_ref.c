/* csytrf_ref.c — Complex single-precision symmetric indefinite LDL^T factorization.
 * A = L * D * L^T  (complex symmetric, NOT Hermitian — no conjugates).
 * Same algorithm as ssytrf_ref.c using complex arithmetic.
 * NOTE: No Fortran aliases exported.
 */
#include <blas_reference.h>

typedef float _Complex fc;

static int csytrf_lower(int n, fc *a, int lda, int *ipiv) {
    for (int j = 0; j < n; j++) {
        fc d = a[j + (j * lda)];
        for (int k = 0; k < j; k++) {
            fc ljk = a[j + (k * lda)];
            fc dk = a[k + (k * lda)];
            d -= ljk * ljk * dk;
        }
        if (d == 0) {
            return j + 1;
        }
        a[j + (j * lda)] = d;
        ipiv[j] = j + 1;

        for (int i = j + 1; i < n; i++) {
            fc lij = a[i + (j * lda)];
            for (int k = 0; k < j; k++) {
                lij -= a[i + (k * lda)] * a[k + (k * lda)] * a[j + (k * lda)];
            }
            a[i + (j * lda)] = lij / d;
        }
    }
    return 0;
}

static int csytrf_upper(int n, fc *a, int lda, int *ipiv) {
    for (int j = n - 1; j >= 0; j--) {
        fc d = a[j + (j * lda)];
        for (int k = j + 1; k < n; k++) {
            fc ujk = a[j + (k * lda)];
            fc dk = a[k + (k * lda)];
            d -= ujk * ujk * dk;
        }
        if (d == 0) {
            return j + 1;
        }
        a[j + (j * lda)] = d;
        ipiv[j] = j + 1;

        for (int i = 0; i < j; i++) {
            fc uij = a[i + (j * lda)];
            for (int k = j + 1; k < n; k++) {
                uij -= a[i + (k * lda)] * a[k + (k * lda)] * a[j + (k * lda)];
            }
            a[i + (j * lda)] = uij / d;
        }
    }
    return 0;
}

LAPACK_KERNEL int csytrf_ref(char uplo, int n, fc *a, int lda, int *ipiv) {
    if (n == 0)
        return 0;
    if (uplo == 'L' || uplo == 'l')
        return csytrf_lower(n, a, lda, ipiv);
    return csytrf_upper(n, a, lda, ipiv);
}
