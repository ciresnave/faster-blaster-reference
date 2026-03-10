/* zhetrf_ref.c — Complex double-precision Hermitian indefinite LDL^H factorization.
 * A = L * D * L^H  (Hermitian — uses conjugates; D is real diagonal).
 * NOTE: No Fortran aliases exported.
 */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>


typedef double _Complex dc;

static int zhetrf_lower(int n, dc *a, int lda, int *ipiv) {
    for (int j = 0; j < n; j++) {
        double dj = creal(a[j * lda + j]);
        for (int k = 0; k < j; k++) {
            dc zjk = a[j * lda + k];
            double dk = creal(a[k * lda + k]);
            dj -= (creal(zjk) * creal(zjk) + cimag(zjk) * cimag(zjk)) * dk;
        }
        if (dj == 0.0) {
            return j + 1;
        }
        a[j * lda + j] = __builtin_complex(dj, 0.0);
        ipiv[j] = j + 1;

        for (int i = j + 1; i < n; i++) {
            dc lij = a[i * lda + j];
            for (int k = 0; k < j; k++) {
                double dk = creal(a[k * lda + k]);
                lij -= a[i * lda + k] * dk * conj(a[j * lda + k]);
            }
            a[i * lda + j] = lij / dj;
        }
    }
    return 0;
}

static int zhetrf_upper(int n, dc *a, int lda, int *ipiv) {
    for (int j = n - 1; j >= 0; j--) {
        double dj = creal(a[j * lda + j]);
        for (int k = j + 1; k < n; k++) {
            dc ujk = a[j * lda + k];
            double dk = creal(a[k * lda + k]);
            dj -= (creal(ujk) * creal(ujk) + cimag(ujk) * cimag(ujk)) * dk;
        }
        if (dj == 0.0) {
            return j + 1;
        }
        a[j * lda + j] = __builtin_complex(dj, 0.0);
        ipiv[j] = j + 1;

        for (int i = 0; i < j; i++) {
            dc uij = a[i * lda + j];
            for (int k = j + 1; k < n; k++) {
                double dk = creal(a[k * lda + k]);
                uij -= a[i * lda + k] * dk * conj(a[j * lda + k]);
            }
            a[i * lda + j] = uij / dj;
        }
    }
    return 0;
}

LAPACK_KERNEL int zhetrf_ref(char uplo, int n, dc *a, int lda, int *ipiv) {
    if (n == 0) {
        return 0;
    }
    if (uplo == 'L' || uplo == 'l') {
        return zhetrf_lower(n, a, lda, ipiv);
    }
    return zhetrf_upper(n, a, lda, ipiv);
}
