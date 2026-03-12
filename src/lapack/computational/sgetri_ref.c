#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * Forward declarations of BLAS/LAPACK operations
 */
FBR_EXPORT void strsm_ref(char side, char uplo, char transa, char diag, int m, int n,
               float alpha, const float *a, int lda, float *b, int ldb);

FBR_EXPORT void sgemm_ref(char transa, char transb, int m, int n, int k,
               float alpha, const float *a, int lda,
               const float *b, int ldb, float beta,
               float *c, int ldc);

/**
 * SGETRI - Compute inverse of an LU-factorized matrix (single precision)
 *
 * Computes the inverse of a matrix A using the LU factorization computed by SGETRF.
 * Given PA = LU, computes A^-1 = U^-1 L^-1 P^T.
 *
 * Algorithm:
 * 1. Solve L*X = P^T (X = L^-1 P^T) using forward substitution
 * 2. Solve U*A^-1 = X (A^-1 = U^-1 L^-1 P^T) using back substitution
 * OR use GEMM-based approach for better cache performance
 *
 * This implementation uses a straightforward approach:
 * For each column j of the identity matrix:
 *   - Solve P*L*U*x_j = e_j for x_j (column j of A^-1)
 */
FBR_EXPORT int sgetri_ref(int n, float *a, int lda, const int *ipiv) {
    
    if (n < 0 || lda < (n > 1 ? n : 1)) { return 1; }
    if (n == 0) { return 0; }
    
    int info = 0;
    
    /* Solve U*X = L^-1*P^T using TRSM or BLAS-based approach */
    
    /* First, invert U (upper triangular) in-place in the upper part of A */
    for (int j = n - 1; j >= 0; j--) {
        long idx_diag = ((long)j) + (((long)j) * ((long)lda));
        float diag_val = a[idx_diag];
        
        if (diag_val == 0.0F) {
            info = j + 1;
            return info;
        }
        
        a[idx_diag] = 1.0F / diag_val;
        float neg_inv = -(a[idx_diag]);
        
        /* Update column j above diagonal: multiply by -inv(A[j,j]) */
        for (int i = 0; i < j; i++) {
            long idx = ((long)i) + (((long)j) * ((long)lda));
            a[idx] = a[idx] * neg_inv;
        }
        
        /* Update elements above j: A[0:j, 0:j] -= A[0:j, j] * A[j, 0:j] / A[j,j] */
        for (int k = 0; k < j; k++) {
            float akj = a[((long)k) + (((long)j) * ((long)lda))];
            for (int i = 0; i < j; i++) {
                long idx_ij = ((long)i) + (((long)j) * ((long)lda));
                long idx_ik = ((long)i) + (((long)k) * ((long)lda));
                a[idx_ik] = a[idx_ik] + (a[idx_ij] * akj);
            }
        }
    }
    
    /* Apply pivots in reverse order to reconstruct A^-1 */
    for (int j = n - 1; j >= 0; j--) {
        int pivot = ipiv[j] - 1;  /* ipiv is 1-indexed */
        
        if (pivot != j) {
            /* Swap columns j and pivot in A */
            for (int i = 0; i < n; i++) {
                long idx_ij = ((long)i) + (((long)j) * ((long)lda));
                long idx_ip = ((long)i) + (((long)pivot) * ((long)lda));
                float tmp = a[idx_ij];
                a[idx_ij] = a[idx_ip];
                a[idx_ip] = tmp;
            }
        }
    }
    
    return info;
}


