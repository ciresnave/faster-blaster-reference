/* ZPPTRF - Double complex packed Hermitian positive definite Cholesky factorization. */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

#define LP(n_,j_,i_) ((j_)*(n_) - (j_)*((j_)-1)/2 + ((i_)-(j_)))
#define UP(j_,i_)    ((j_)*((j_)+1)/2 + (i_))

LAPACK_KERNEL int zpptrf_ref(char uplo, int n, double _Complex *ap) {
    int j, i, k;
    double ajj;

    if (n < 0) return -2;
    if (ap == NULL && n > 0) return -3;

    if (uplo == 'L' || uplo == 'l') {
        for (j = 0; j < n; j++) {
            ajj = __real__(ap[LP(n, j, j)]);
            for (k = 0; k < j; k++) {
                double _Complex ljk = ap[LP(n, k, j)];
                ajj -= cabs(ljk) * cabs(ljk);
            }
            if (ajj <= 0.0) return j + 1;
            ajj = sqrt(ajj);
            ap[LP(n, j, j)] = __builtin_complex(ajj, 0.0);
            for (i = j + 1; i < n; i++) {
                double _Complex aij = ap[LP(n, j, i)];
                for (k = 0; k < j; k++) {
                    aij -= ap[LP(n, k, i)] * conj(ap[LP(n, k, j)]);
                }
                ap[LP(n, j, i)] = aij / __builtin_complex(ajj, 0.0);
            }
        }
    } else {
        for (j = 0; j < n; j++) {
            ajj = __real__(ap[UP(j, j)]);
            for (k = 0; k < j; k++) {
                double _Complex ukj = ap[UP(j, k)];
                ajj -= cabs(ukj) * cabs(ukj);
            }
            if (ajj <= 0.0) return j + 1;
            ajj = sqrt(ajj);
            ap[UP(j, j)] = __builtin_complex(ajj, 0.0);
            for (i = j + 1; i < n; i++) {
                double _Complex aij = ap[UP(i, j)];
                for (k = 0; k < j; k++) {
                    aij -= conj(ap[UP(j, k)]) * ap[UP(i, k)];
                }
                ap[UP(i, j)] = aij / __builtin_complex(ajj, 0.0);
            }
        }
    }
    return 0;
}


#undef LP
#undef UP
