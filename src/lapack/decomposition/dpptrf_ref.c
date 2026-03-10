/* DPPTRF - Double-precision packed symmetric positive definite Cholesky factorization. */
#include <blas_reference.h>
#include <math.h>

#define LP(n_,j_,i_) ((j_)*(n_) - (j_)*((j_)-1)/2 + ((i_)-(j_)))
#define UP(j_,i_)    ((j_)*((j_)+1)/2 + (i_))

LAPACK_KERNEL int dpptrf_ref(char uplo, int n, double *ap) {
    int j, i, k;
    double ajj;

    if (n < 0) return -2;
    if (ap == NULL && n > 0) return -3;

    if (uplo == 'L' || uplo == 'l') {
        for (j = 0; j < n; j++) {
            ajj = ap[LP(n, j, j)];
            for (k = 0; k < j; k++) {
                double ljk = ap[LP(n, k, j)];
                ajj -= ljk * ljk;
            }
            if (ajj <= 0.0) return j + 1;
            ajj = sqrt(ajj);
            ap[LP(n, j, j)] = ajj;
            for (i = j + 1; i < n; i++) {
                double aij = ap[LP(n, j, i)];
                for (k = 0; k < j; k++) {
                    aij -= ap[LP(n, k, i)] * ap[LP(n, k, j)];
                }
                ap[LP(n, j, i)] = aij / ajj;
            }
        }
    } else {
        for (j = 0; j < n; j++) {
            ajj = ap[UP(j, j)];
            for (k = 0; k < j; k++) {
                double ukj = ap[UP(j, k)];
                ajj -= ukj * ukj;
            }
            if (ajj <= 0.0) return j + 1;
            ajj = sqrt(ajj);
            ap[UP(j, j)] = ajj;
            for (i = j + 1; i < n; i++) {
                double aij = ap[UP(i, j)];
                for (k = 0; k < j; k++) {
                    aij -= ap[UP(j, k)] * ap[UP(i, k)];
                }
                ap[UP(i, j)] = aij / ajj;
            }
        }
    }
    return 0;
}


#undef LP
#undef UP
