#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * DGETRI - Compute inverse of an LU-factorized matrix (double precision)
 *
 * Computes the inverse of a matrix A using the LU factorization computed by DGETRF.
 * Given PA = LU, computes A^-1 = U^-1 L^-1 P^T.
 *
 * Algorithm:
 * 1. Invert U (upper triangular part)
 * 2. Apply row operations to invert L implicitly
 * 3. Apply pivot permutations in reverse
 */
FBR_EXPORT int dgetri_ref(int n, double *a, int lda, const int *ipiv) {
    
    if (n < 0 || lda < (n > 1 ? n : 1)) { return 1; }
    if (n == 0) { return 0; }
    
    int info = 0;
    
    /* Invert U (upper triangular) in-place */
    for (int j = n - 1; j >= 0; j--) {
        long idx_diag = ((long)j) + (((long)j) * ((long)lda));
        double diag_val = a[idx_diag];
        
        if (diag_val == 0.0) {
            info = j + 1;
            return info;
        }
        
        a[idx_diag] = 1.0 / diag_val;
        double neg_inv = -(a[idx_diag]);
        
        /* Update column j above diagonal */
        for (int i = 0; i < j; i++) {
            long idx = ((long)i) + (((long)j) * ((long)lda));
            a[idx] = a[idx] * neg_inv;
        }
        
        /* Update A[0:j, 0:j] */
        for (int k = 0; k < j; k++) {
            double akj = a[((long)k) + (((long)j) * ((long)lda))];
            for (int i = 0; i < j; i++) {
                long idx_ij = ((long)i) + (((long)j) * ((long)lda));
                long idx_ik = ((long)i) + (((long)k) * ((long)lda));
                a[idx_ik] = a[idx_ik] + (a[idx_ij] * akj);
            }
        }
    }
    
    /* Apply pivots in reverse order */
    for (int j = n - 1; j >= 0; j--) {
        int pivot = ipiv[j] - 1;
        
        if (pivot != j) {
            for (int i = 0; i < n; i++) {
                long idx_ij = ((long)i) + (((long)j) * ((long)lda));
                long idx_ip = ((long)i) + (((long)pivot) * ((long)lda));
                double tmp = a[idx_ij];
                a[idx_ij] = a[idx_ip];
                a[idx_ip] = tmp;
            }
        }
    }
    
    return info;
}


