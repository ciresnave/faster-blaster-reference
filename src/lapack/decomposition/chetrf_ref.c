/* chetrf_ref.c — Complex single-precision Hermitian indefinite LDL^H factorization.
 * A = L * D * L^H  (Hermitian — uses conjugates; D is real diagonal).
 * NOTE: No Fortran aliases exported.
 */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>


typedef float _Complex fc;

static int chetrf_lower(int n, fc *a, int lda, int *ipiv) {
    for (int j = 0; j < n; j++) {
        float dj = crealf(a[j * lda + j]);
        for (int k = 0; k < j; k++) {
            fc ljk = a[j * lda + k];
            float dk = crealf(a[k * lda + k]);
            dj -= (crealf(ljk) * crealf(ljk) + cimagf(ljk) * cimagf(ljk)) * dk;
        }
        if (dj == 0.0f) {
            return j + 1;
        }
        a[j * lda + j] = __builtin_complex(dj, 0.0f);
        ipiv[j] = j + 1;

        for (int i = j + 1; i < n; i++) {
            fc lij = a[i * lda + j];
            for (int k = 0; k < j; k++) {
                float dk = crealf(a[k * lda + k]);
                lij -= a[i * lda + k] * dk * conjf(a[j * lda + k]);
            }
            a[i * lda + j] = lij / dj;
        }
    }
    return 0;
}

static int chetrf_upper(int n, fc *a, int lda, int *ipiv) {
    for (int j = n - 1; j >= 0; j--) {
        float dj = crealf(a[j * lda + j]);
        for (int k = j + 1; k < n; k++) {
            fc ujk = a[j * lda + k];
            float dk = crealf(a[k * lda + k]);
            dj -= (crealf(ujk) * crealf(ujk) + cimagf(ujk) * cimagf(ujk)) * dk;
        }
        if (dj == 0.0f) {
            return j + 1;
        }
        a[j * lda + j] = __builtin_complex(dj, 0.0f);
        ipiv[j] = j + 1;

        for (int i = 0; i < j; i++) {
            fc uij = a[i * lda + j];
            for (int k = j + 1; k < n; k++) {
                float dk = crealf(a[k * lda + k]);
                uij -= a[i * lda + k] * dk * conjf(a[j * lda + k]);
            }
            a[i * lda + j] = uij / dj;
        }
    }
    return 0;
}

LAPACK_KERNEL int chetrf_ref(char uplo, int n, fc *a, int lda, int *ipiv) {
    if (n == 0) {
        return 0;
    }
    if (uplo == 'L' || uplo == 'l') {
        return chetrf_lower(n, a, lda, ipiv);
    }
    return chetrf_upper(n, a, lda, ipiv);
}
