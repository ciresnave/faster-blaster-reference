/* ZPPTRS - Double complex packed Hermitian positive definite Cholesky solve. */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

#define LP(n_,j_,i_) ((j_)*(n_) - (j_)*((j_)-1)/2 + ((i_)-(j_)))
#define UP(j_,i_)    ((j_)*((j_)+1)/2 + (i_))

LAPACK_KERNEL int zpptrs_ref(char uplo, int n, int nrhs,
                              const double _Complex *ap, double _Complex *b, int ldb) {
    int j, i, k, rhs;
    if (n < 0) return -2;
    if (nrhs < 0) return -3;

    if (uplo == 'L' || uplo == 'l') {
        for (rhs = 0; rhs < nrhs; rhs++) {
            double _Complex *x = b + rhs * ldb;
            /* Forward: L * Y = B */
            for (j = 0; j < n; j++) {
                double _Complex sum = x[j];
                for (k = 0; k < j; k++) { sum -= ap[LP(n, k, j)] * x[k]; }
                x[j] = sum / __real__(ap[LP(n, j, j)]);
            }
            /* Backward: L^H * X = Y */
            for (j = n - 1; j >= 0; j--) {
                double _Complex sum = x[j];
                for (i = j + 1; i < n; i++) { sum -= conj(ap[LP(n, j, i)]) * x[i]; }
                x[j] = sum / __real__(ap[LP(n, j, j)]);
            }
        }
    } else {
        for (rhs = 0; rhs < nrhs; rhs++) {
            double _Complex *x = b + rhs * ldb;
            /* Forward: U^H * Y = B */
            for (j = 0; j < n; j++) {
                double _Complex sum = x[j];
                for (k = 0; k < j; k++) { sum -= conj(ap[UP(j, k)]) * x[k]; }
                x[j] = sum / __real__(ap[UP(j, j)]);
            }
            /* Backward: U * X = Y */
            for (j = n - 1; j >= 0; j--) {
                double _Complex sum = x[j];
                for (i = j + 1; i < n; i++) { sum -= ap[UP(i, j)] * x[i]; }
                x[j] = sum / __real__(ap[UP(j, j)]);
            }
        }
    }
    return 0;
}

#undef LP
#undef UP
