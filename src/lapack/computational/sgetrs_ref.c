#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * Forward declarations of BLAS operations
 */
FBR_EXPORT void strsm_ref(char side, char uplo, char transa, char diag, int m, int n,
               float alpha, const float *a, int lda, float *b, int ldb);

/**
 * SGETRS - Solve linear system using LU factorization (single precision)
 *
 * Solves a system of linear equations A*X = B using the LU factorization
 * computed by SGETRF. Given PA = LU (where P is permutation), solves:
 *   A*X = B  by solving  L*(U*X) = P*B
 *
 * Algorithm:
 * 1. Apply permutation P to RHS: B := P*B
 * 2. Solve L*Y = B for Y using forward substitution
 * 3. Solve U*X = Y for X using back substitution
 *
 * Parameters:
 *   trans: 'N' (solve A*X=B), 'T' (solve A^T*X=B), 'C' (solve A^H*X=B, not used for real)
 *   n: order of matrix
 *   nrhs: number of RHS
 *   a, lda: LU factorization from SGETRF
 *   ipiv: pivot indices from SGETRF (1-indexed)
 *   b, ldb: RHS matrix B (input), solution X (output)
 */
FBR_EXPORT int sgetrs_ref(char trans, int n, int nrhs, const float *a, int lda,
               const int *ipiv, float *b, int ldb) {
    
    if (n < 0 || nrhs < 0 || lda < (n > 1 ? n : 1) || ldb < (n > 1 ? n : 1)) {
        return 1;
    }
    
    if (n == 0 || nrhs == 0) { return 0; }
    
    if (trans == 'N') {
        /* Solve A*X = B */
        
        /* Apply permutation P to B: B := P*B (row-major: b[row,col] = b[row*ldb+col]) */
        for (int i = 0; i < n; i++) {
            int pivot = ipiv[i] - 1;  /* ipiv is 1-indexed */
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = (((long)i)     * ((long)ldb)) + ((long)j);  /* b[i,j] */
                    long idx_p = (((long)pivot) * ((long)ldb)) + ((long)j);  /* b[pivot,j] */
                    float tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }
        
        /* Solve L*Y = B using forward substitution (L stored in lower part of A) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 1; i < n; i++) {
                float sum = b[(((long)i) * ((long)ldb)) + ((long)j)];  /* b[i,j] */
                for (int k = 0; k < i; k++) {
                    long idx_ik = (((long)i) * ((long)lda)) + ((long)k);  /* a[i,k] */
                    long idx_kj = (((long)k) * ((long)ldb)) + ((long)j);  /* b[k,j] */
                    sum = sum - (a[idx_ik] * b[idx_kj]);
                }
                b[(((long)i) * ((long)ldb)) + ((long)j)] = sum;
            }
        }
        
        /* Solve U*X = Y using back substitution (U stored in upper part of A) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                float sum = b[(((long)i) * ((long)ldb)) + ((long)j)];  /* b[i,j] */
                long idx_diag = (((long)i) * ((long)lda)) + ((long)i);  /* a[i,i] */
                for (int k = i + 1; k < n; k++) {
                    long idx_ik = (((long)i) * ((long)lda)) + ((long)k);  /* a[i,k] */
                    long idx_kj = (((long)k) * ((long)ldb)) + ((long)j);  /* b[k,j] */
                    sum = sum - (a[idx_ik] * b[idx_kj]);
                }
                b[(((long)i) * ((long)ldb)) + ((long)j)] = sum / a[idx_diag];
            }
        }
        
    } else if (trans == 'T') {
        /* Solve A^T*X = B */
        
        /* Solve U^T*Y = B using forward substitution */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                float sum = b[(((long)i) * ((long)ldb)) + ((long)j)];  /* b[i,j] */
                for (int k = 0; k < i; k++) {
                    long idx_ki = (((long)k) * ((long)lda)) + ((long)i);  /* a[k,i] (= U^T[i,k]) */
                    long idx_kj = (((long)k) * ((long)ldb)) + ((long)j);  /* b[k,j] */
                    sum = sum - (a[idx_ki] * b[idx_kj]);
                }
                long idx_diag = (((long)i) * ((long)lda)) + ((long)i);  /* a[i,i] */
                b[(((long)i) * ((long)ldb)) + ((long)j)] = sum / a[idx_diag];
            }
        }
        
        /* Solve L^T*X = Y using back substitution */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 1; i--) {
                float sum = b[(((long)i) * ((long)ldb)) + ((long)j)];  /* b[i,j] */
                for (int k = i + 1; k < n; k++) {
                    long idx_ik = (((long)i) * ((long)lda)) + ((long)k);  /* a[i,k] (= L^T[k,i]) */
                    long idx_kj = (((long)k) * ((long)ldb)) + ((long)j);  /* b[k,j] */
                    sum = sum - (a[idx_ik] * b[idx_kj]);
                }
                b[(((long)i) * ((long)ldb)) + ((long)j)] = sum;
            }
        }
        
        /* Apply permutation P^T: swap back using ipiv */
        for (int i = n - 1; i >= 0; i--) {
            int pivot = ipiv[i] - 1;
            if (pivot != i) {
                for (int j = 0; j < nrhs; j++) {
                    long idx_i = (((long)i)     * ((long)ldb)) + ((long)j);  /* b[i,j] */
                    long idx_p = (((long)pivot) * ((long)ldb)) + ((long)j);  /* b[pivot,j] */
                    float tmp = b[idx_i];
                    b[idx_i] = b[idx_p];
                    b[idx_p] = tmp;
                }
            }
        }
    }
    
    return 0;
}


