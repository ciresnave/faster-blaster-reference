#include <stddef.h>
#include <fbr_export.h>
#include <stdint.h>
#include "../../../include/complex_math_builtins.h"

/**
 * Forward declarations
 */
FBR_EXPORT void clarfg_ref(int n, float _Complex *alpha, float _Complex *x, int incx, float _Complex *tau);

FBR_EXPORT void clarf_ref(char side, char trans, int m, int n,
               const float _Complex *v, int incv, float _Complex tau,
               float _Complex *c, int ldc);

/**
 * CGERQF - Compute RQ factorization (complex single precision)
 *
 * Computes an RQ decomposition of an m-by-n complex matrix A:
 *   A = R * Q
 * where:
 *   R is min(m,n)-by-n upper trapezoidal
 *   Q is an m-by-m unitary matrix
 */
FBR_EXPORT int cgerqf_ref(int m, int n, float _Complex *a, int lda, float _Complex *tau) {
    
    if (m < 0 || n < 0 || lda < (m > 1 ? m : 1)) { return 1; }
    if (m == 0 || n == 0) { return 0; }
    
    int k = (m < n) ? m : n;
    
    for (int i = k - 1; i >= 0; i--) {
        int row_idx = m - k + i;
        int col_start = i;
        
        if (col_start < n) {
            int nv = n - col_start;
            
            if (nv > 0) {
                long idx_start = ((long)row_idx) + (((long)col_start) * ((long)lda));
                long idx_next = ((long)row_idx) + ((((long)col_start + 1)) * ((long)lda));
                
                clarfg_ref(nv, &a[idx_start], &a[idx_next], lda, &tau[i]);
                
                if (row_idx > 0) {
                    int m_above = row_idx;
                    clarf_ref('R', 'C', m_above, nv, &a[idx_start], lda, tau[i],
                             &a[0 + (((long)col_start) * ((long)lda))], lda);
                }
            }
        }
    }
    
    return 0;
}

