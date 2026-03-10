/* DPPTRS - Double-precision packed symmetric positive definite Cholesky solve. */
#include <blas_reference.h>

#define LP(n_,j_,i_) ((j_)*(n_) - (j_)*((j_)-1)/2 + ((i_)-(j_)))
#define UP(j_,i_)    ((j_)*((j_)+1)/2 + (i_))

LAPACK_KERNEL int dpptrs_ref(char uplo, int n, int nrhs, const double *ap, double *b, int ldb) {
    int j, i, k, rhs;
    if (n < 0) return -2;
    if (nrhs < 0) return -3;

    if (uplo == 'L' || uplo == 'l') {
        for (rhs = 0; rhs < nrhs; rhs++) {
            double *x = b + rhs * ldb;
            for (j = 0; j < n; j++) {
                double sum = x[j];
                for (k = 0; k < j; k++) { sum -= ap[LP(n, k, j)] * x[k]; }
                x[j] = sum / ap[LP(n, j, j)];
            }
            for (j = n - 1; j >= 0; j--) {
                double sum = x[j];
                for (i = j + 1; i < n; i++) { sum -= ap[LP(n, j, i)] * x[i]; }
                x[j] = sum / ap[LP(n, j, j)];
            }
        }
    } else {
        for (rhs = 0; rhs < nrhs; rhs++) {
            double *x = b + rhs * ldb;
            for (j = 0; j < n; j++) {
                double sum = x[j];
                for (k = 0; k < j; k++) { sum -= ap[UP(j, k)] * x[k]; }
                x[j] = sum / ap[UP(j, j)];
            }
            for (j = n - 1; j >= 0; j--) {
                double sum = x[j];
                for (i = j + 1; i < n; i++) { sum -= ap[UP(i, j)] * x[i]; }
                x[j] = sum / ap[UP(j, j)];
            }
        }
    }
    return 0;
}

#undef LP
#undef UP
