/* CPPTRS - Single complex packed Hermitian positive definite Cholesky solve.
 * Solves A*X = B using Cholesky factors from CPPTRF (A = L*L^H or A = U^H*U).
 */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

#define LP(n_,j_,i_) ((j_)*(n_) - (j_)*((j_)-1)/2 + ((i_)-(j_)))
#define UP(j_,i_)    ((j_)*((j_)+1)/2 + (i_))

LAPACK_KERNEL int cpptrs_ref(char uplo, int n, int nrhs,
                              const float _Complex *ap, float _Complex *b, int ldb) {
    int j, i, k, rhs;
    if (n < 0) return -2;
    if (nrhs < 0) return -3;

    if (uplo == 'L' || uplo == 'l') {
        /* Solve L * L^H * X = B */
        for (rhs = 0; rhs < nrhs; rhs++) {
            float _Complex *x = b + rhs * ldb;
            /* Forward: L * Y = B */
            for (j = 0; j < n; j++) {
                float _Complex sum = x[j];
                for (k = 0; k < j; k++) {
                    sum -= ap[LP(n, k, j)] * x[k]; /* L[j,k] */
                }
                x[j] = sum / __real__(ap[LP(n, j, j)]); /* divide by real diagonal */
            }
            /* Backward: L^H * X = Y */
            for (j = n - 1; j >= 0; j--) {
                float _Complex sum = x[j];
                for (i = j + 1; i < n; i++) {
                    sum -= conjf(ap[LP(n, j, i)]) * x[i]; /* conj(L[i,j]) */
                }
                x[j] = sum / __real__(ap[LP(n, j, j)]);
            }
        }
    } else { /* 'U': Solve U^H * U * X = B */
        for (rhs = 0; rhs < nrhs; rhs++) {
            float _Complex *x = b + rhs * ldb;
            /* Forward: U^H * Y = B */
            for (j = 0; j < n; j++) {
                float _Complex sum = x[j];
                for (k = 0; k < j; k++) {
                    sum -= conjf(ap[UP(j, k)]) * x[k]; /* conj(U[k,j]) */
                }
                x[j] = sum / __real__(ap[UP(j, j)]);
            }
            /* Backward: U * X = Y */
            for (j = n - 1; j >= 0; j--) {
                float _Complex sum = x[j];
                for (i = j + 1; i < n; i++) {
                    sum -= ap[UP(i, j)] * x[i]; /* U[j,i] = AP[UP(i,j)] */
                }
                x[j] = sum / __real__(ap[UP(j, j)]);
            }
        }
    }
    return 0;
}

#undef LP
#undef UP
