/* CPPTRF - Single complex packed Hermitian positive definite Cholesky factorization.
 *
 * For Hermitian A: A = L*L^H ('L') or A = U^H*U ('U'), packed storage.
 * Diagonal of A must be real-valued (Hermitian property).
 */
#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

#define LP(n_,j_,i_) ((j_)*(n_) - (j_)*((j_)-1)/2 + ((i_)-(j_)))
#define UP(j_,i_)    ((j_)*((j_)+1)/2 + (i_))

LAPACK_KERNEL int cpptrf_ref(char uplo, int n, float _Complex *ap) {
    int j, i, k;
    float ajj;

    if (n < 0) return -2;
    if (ap == NULL && n > 0) return -3;

    if (uplo == 'L' || uplo == 'l') {
        for (j = 0; j < n; j++) {
            /* Diagonal is real for Hermitian matrix */
            ajj = __real__(ap[LP(n, j, j)]);
            for (k = 0; k < j; k++) {
                float _Complex ljk = ap[LP(n, k, j)]; /* L[j,k] */
                ajj -= cabsf(ljk) * cabsf(ljk);        /* |L[j,k]|^2 */
            }
            if (ajj <= 0.0f) return j + 1;
            ajj = sqrtf(ajj);
            ap[LP(n, j, j)] = __builtin_complex(ajj, 0.0f);
            /* L[i,j] = (A[i,j] - sum_{k<j} L[i,k]*conj(L[j,k])) / L[j,j] */
            for (i = j + 1; i < n; i++) {
                float _Complex aij = ap[LP(n, j, i)];
                for (k = 0; k < j; k++) {
                    aij -= ap[LP(n, k, i)] * conjf(ap[LP(n, k, j)]);
                }
                ap[LP(n, j, i)] = aij / __builtin_complex(ajj, 0.0f);
            }
        }
    } else { /* 'U': A = U^H * U */
        for (j = 0; j < n; j++) {
            ajj = __real__(ap[UP(j, j)]);
            for (k = 0; k < j; k++) {
                float _Complex ukj = ap[UP(j, k)]; /* U[k,j] */
                ajj -= cabsf(ukj) * cabsf(ukj);
            }
            if (ajj <= 0.0f) return j + 1;
            ajj = sqrtf(ajj);
            ap[UP(j, j)] = __builtin_complex(ajj, 0.0f);
            /* U[j,i] = (A[j,i] - sum_{k<j} conj(U[k,j])*U[k,i]) / U[j,j]  for i > j */
            for (i = j + 1; i < n; i++) {
                float _Complex aij = ap[UP(i, j)]; /* U[j,i] stored as AP[UP(i,j)] */
                for (k = 0; k < j; k++) {
                    aij -= conjf(ap[UP(j, k)]) * ap[UP(i, k)];
                }
                ap[UP(i, j)] = aij / __builtin_complex(ajj, 0.0f);
            }
        }
    }
    return 0;
}


#undef LP
#undef UP
