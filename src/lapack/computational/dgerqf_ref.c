#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * Forward declarations of Householder functions
 */
FBR_EXPORT void dlarfg_ref(int n, double *alpha, double *x, int incx, double *tau);

FBR_EXPORT void dlarf_ref(char side, char trans, int m, int n,
               const double *v, int incv, double tau,
               double *c, int ldc);

/**
 * DGERQF - Compute RQ factorization (double precision)
 *
 * Computes an RQ decomposition of an m-by-n matrix A:
 *   A = R * Q
 * where:
 *   R is min(m,n)-by-n upper trapezoidal
 *   Q is an m-by-m orthogonal matrix
 *
 * Algorithm works backwards (bottom-right to top-left) through Householder reflections.
 */
FBR_EXPORT int dgerqf_ref(int m, int n, double *a, int lda, double *tau) {
    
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
            int nv = n - col_start;
            
            if (nv > 0) {
                long idx_start = ((long)row_idx) + (((long)col_start) * ((long)lda));
                long idx_next = ((long)row_idx) + ((((long)col_start + 1)) * ((long)lda));
                
                dlarfg_ref(nv, &a[idx_start], &a[idx_next], lda, &tau[i]);
                
                /* Apply H(i) to remaining rows on the right */
                if (row_idx > 0) {
                    int m_above = row_idx;
                    dlarf_ref('R', 'T', m_above, nv, &a[idx_start], lda, tau[i],
                             &a[0 + (((long)col_start) * ((long)lda))], lda);
                }
            }
        }
    }
    
    return 0;
}


