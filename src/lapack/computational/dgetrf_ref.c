#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * DGETRF - Compute LU factorization (double precision)
 *
 * Computes an LU factorization of a general m-by-n matrix A using partial pivoting:
 *   A = P*L*U
 * where:
 *   P is a permutation matrix
 *   L is lower triangular with 1s on diagonal
 *   U is upper triangular
 *
 * The factorization is stored in-place in A, with L below the diagonal and U on/above.
 * Pivot indices are stored in ipiv array.
 *
 * Algorithm: Partial pivoting LU decomposition
 *  For k = 0 to min(m,n)-1:
 *    1. Find pivot (max abs element in column k from row k to m-1)
 *    2. Swap rows k and pivot_row
 *    3. Compute multipliers L[i,k] = A[i,k] / A[k,k]
 *    4. Update trailing submatrix using rank-1 update
 */
FBR_EXPORT int dgetrf_ref(int m, int n, double *a, int lda, int *ipiv) {
    
    if (m < 0 || n < 0 || lda < (n > 1 ? n : 1)) {
        return 1;  /* Invalid dimensions */
    }
    
    if (m == 0 || n == 0) {
        return 0;  /* Nothing to compute */
    }
    
    int info = 0;  /* 0 = success, >0 = singular at column k */
    int k = (m < n) ? m : n;
    
    for (int i = 0; i < k; i++) {
        /* Find pivot: max abs element in A[i:m, i] — row-major: a[row,col] = a[row*lda+col] */
        long idx_diag = (((long)i) * ((long)lda)) + ((long)i);  /* a[i,i] */
        int pivot_row = i;
        double pivot_val = fabs(a[idx_diag]);
        
        for (int j = i + 1; j < m; j++) {
            long idx_below = (((long)j) * ((long)lda)) + ((long)i);  /* a[j,i] */
            double abs_val = fabs(a[idx_below]);
            if (abs_val > pivot_val) {
                pivot_val = abs_val;
                pivot_row = j;
            }
        }
        
        /* Store pivot index (1-indexed for LAPACK convention) */
        ipiv[i] = pivot_row + 1;
        
        /* Swap rows i and pivot_row if needed */
        if (pivot_row != i) {
            for (int j = 0; j < n; j++) {
                long idx_i = (((long)i)         * ((long)lda)) + ((long)j);  /* a[i,j] */
                long idx_p = (((long)pivot_row) * ((long)lda)) + ((long)j);  /* a[pivot_row,j] */
                double tmp = a[idx_i];
                a[idx_i] = a[idx_p];
                a[idx_p] = tmp;
            }
        }
        
        /* Check for zero pivot */
        if (a[idx_diag] == 0.0) {
            if (info == 0) {
                info = i + 1;  /* Record first singular column */
            }
            continue;
        }
        
        /* Compute multipliers L[i+1:m, i] = A[i+1:m, i] / A[i, i] */
        double pivot_inv = 1.0 / a[idx_diag];
        for (int j = i + 1; j < m; j++) {
            long idx = (((long)j) * ((long)lda)) + ((long)i);  /* a[j,i] */
            a[idx] = a[idx] * pivot_inv;
        }
        
        /* Update trailing submatrix A[i+1:m, i+1:n] -= L[i+1:m, i] * U[i, i+1:n] */
        for (int j = i + 1; j < n; j++) {
            double u_ij = a[(((long)i) * ((long)lda)) + ((long)j)];  /* a[i,j] */
            for (int row = i + 1; row < m; row++) {
                long idx_a = (((long)row) * ((long)lda)) + ((long)j);  /* a[row,j] */
                long idx_l = (((long)row) * ((long)lda)) + ((long)i);  /* a[row,i] */
                a[idx_a] = a[idx_a] - (a[idx_l] * u_ij);
            }
        }
    }
    
    return info;
}


