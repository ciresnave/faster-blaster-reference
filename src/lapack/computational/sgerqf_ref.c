#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * Forward declarations of Householder functions
 */
FBR_EXPORT void slarfg_ref(int n, float *alpha, float *x, int incx, float *tau);

FBR_EXPORT void slarf_ref(char side, char trans, int m, int n,
               const float *v, int incv, float tau,
               float *c, int ldc);

/**
 * SGERQF - Compute RQ factorization (single precision)
 *
 * Computes an RQ decomposition of an m-by-n matrix A:
 *   A = R * Q
 * where:
 *   R is min(m,n)-by-n upper trapezoidal
 *   Q is an m-by-m orthogonal matrix
 *
 * The factorization is computed by working backwards (bottom-right to top-left)
 * through Householder reflections stored in A and tau.
 *
 * Algorithm:
 * - For k = min(m,n)-1 down to 0:
 *   1. Generate Householder reflection H(k) for row m-k
 *   2. Apply H(k) to rows above (from upper rows backward)
 * - Tau values are stored in tau array
 */
FBR_EXPORT int sgerqf_ref(int m, int n, float *a, int lda, float *tau) {
    
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) {
        return 1;
    }
    
    if (m == 0 || n == 0) {
        return 0;
    }
    
    int k = (m < n) ? m : n;
    
    /* Work backwards from the bottom-right corner */
    for (int i = k - 1; i >= 0; i--) {
        /* Row index in matrix A is m - k + i */
        int row_idx = m - k + i;
        
        /* Column index where reflection starts: i */
        int col_start = i;
        
        /* Generate Householder reflection for row row_idx, columns col_start:n-1 */
        if (col_start < n) {
            /* Compute nv = number of elements to right of diagonal in this row */
            int nv = n - col_start;
            
            if (nv > 0) {
                /* Call LARFG to generate reflection */
                /* LARFG expects: alpha at position pointer, x points to remaining elements */
                /* For RQ, we work with row storage, increment=lda (column stride) */
                long idx_start = ((long)row_idx) + (((long)col_start) * ((long)lda));
                long idx_next = ((long)row_idx) + ((((long)col_start + 1)) * ((long)lda));
                
                slarfg_ref(nv, &a[idx_start], &a[idx_next], lda, &tau[i]);
                
                /* Apply H(i) to remaining rows (0 to row_idx-1) on the right */
                if (row_idx > 0) {
                    int m_above = row_idx;
                    slarf_ref('R', 'T', m_above, nv, &a[idx_start], lda, tau[i],
                             &a[0 + (((long)col_start) * ((long)lda))], lda);
                }
            }
        }
    }
    
    return 0;
}


