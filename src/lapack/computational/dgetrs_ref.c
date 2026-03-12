#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * DGETRS - Solve linear system using LU factorization (double precision)
 *
 * Solves a system of linear equations A*X = B using the LU factorization
 * computed by DGETRF. Given PA = LU, solves A*X = B or A^T*X = B.
 *
 * Row-major storage: element (row, col) at a[row*lda + col].
 */
FBR_EXPORT int dgetrs_ref(char trans, int n, int nrhs, const double *a, int lda,
               const int *ipiv, double *b, int ldb) {

    if (n < 0 || nrhs < 0 || lda < (n > 1 ? n : 1) || ldb < (n > 1 ? n : 1)) {
        return 1;
    }

    if (n == 0 || nrhs == 0) { return 0; }

    if (trans == 'N') {
        /* Solve A*X = B */

        /* Apply permutation P to B: swap row i with row ipiv[i]-1 */
        for (int i = 0; i < n; i++) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = ((long)i)     * ((long)ldb) + ((long)j);  /* b[i,j] */
                    long idx_p = ((long)pivot) * ((long)ldb) + ((long)j);  /* b[pivot,j] */
                    double tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }

        /* Solve L*Y = B using forward substitution */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 1; i < n; i++) {
                double sum = b[((long)i) * ((long)ldb) + ((long)j)];  /* b[i,j] */
                for (int k = 0; k < i; k++) {
                    long idx_ik = ((long)i) * ((long)lda) + ((long)k);  /* a[i,k] = L[i,k] */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);  /* b[k,j] */
                    sum = sum - (a[idx_ik] * b[idx_kj]);
                }
                b[((long)i) * ((long)ldb) + ((long)j)] = sum;
            }
        }

        /* Solve U*X = Y using back substitution */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double sum = b[((long)i) * ((long)ldb) + ((long)j)];  /* b[i,j] */
                long idx_diag = ((long)i) * ((long)lda) + ((long)i);  /* a[i,i] = U[i,i] */
                for (int k = i + 1; k < n; k++) {
                    long idx_ik = ((long)i) * ((long)lda) + ((long)k);  /* a[i,k] = U[i,k] */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);  /* b[k,j] */
                    sum = sum - (a[idx_ik] * b[idx_kj]);
                }
                b[((long)i) * ((long)ldb) + ((long)j)] = sum / a[idx_diag];
            }
        }

    } else if (trans == 'T') {
        /* Solve A^T*X = B */

        /* Solve U^T*Y = B using forward substitution */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                double sum = b[((long)i) * ((long)ldb) + ((long)j)];  /* b[i,j] */
                for (int k = 0; k < i; k++) {
                    long idx_ki = ((long)k) * ((long)lda) + ((long)i);  /* a[k,i] = U[k,i] transposed */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);  /* b[k,j] */
                    sum = sum - (a[idx_ki] * b[idx_kj]);
                }
                long idx_diag = ((long)i) * ((long)lda) + ((long)i);  /* a[i,i] = U[i,i] */
                b[((long)i) * ((long)ldb) + ((long)j)] = sum / a[idx_diag];
            }
        }

        /* Solve L^T*X = Y using back substitution */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 1; i--) {
                double sum = b[((long)i) * ((long)ldb) + ((long)j)];  /* b[i,j] */
                for (int k = i + 1; k < n; k++) {
                    long idx_ki = ((long)k) * ((long)lda) + ((long)i);  /* a[k,i] = L[k,i] transposed */
                    long idx_kj = ((long)k) * ((long)ldb) + ((long)j);  /* b[k,j] */
                    sum = sum - (a[idx_ki] * b[idx_kj]);
                }
                b[((long)i) * ((long)ldb) + ((long)j)] = sum;
            }
        }

        /* Apply inverse permutation P^T to X */
        for (int i = n - 1; i >= 0; i--) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = ((long)i)     * ((long)ldb) + ((long)j);  /* b[i,j] */
                    long idx_p = ((long)pivot) * ((long)ldb) + ((long)j);  /* b[pivot,j] */
                    double tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }
    }

    return 0;
}


