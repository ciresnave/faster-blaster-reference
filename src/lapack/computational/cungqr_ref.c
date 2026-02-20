#include "../../../include/complex_math_builtins.h"
#include <math.h>

/**
 * Forward declare LARF reference implementation
 * Apply Householder reflection to matrix
 */
extern void clarf_ref(char side, char trans, int m, int n, const float _Complex *v, int incv,
                      float _Complex tau, float _Complex *c, int ldc);

/**
 * CUNGQR - Generate unitary matrix Q from QR factorization (complex single precision)
 *
 * Generates an m-by-n matrix Q with orthonormal columns, which is defined as
 * the first n columns of a product of k elementary reflectors of order m:
 *   Q = H(1) * H(2) * ... * H(k)
 *
 * The Householder vectors and tau values are stored by cgeqrf_ref in the
 * lower triangular part of A and in the tau vector.
 *
 * Algorithm:
 *  1. Initialize Q as identity matrix (or first n columns of identity)
 *  2. Apply Householder reflections in reverse order (backward): H(k), H(k-1), ..., H(1)
 */
int cungqr_ref(int m, int n, int k, float _Complex *a, int lda, const float _Complex *tau) {
    
    if (m < 0 || n < 0 || k < 0) {
        return 1;  /* Invalid dimensions */
    }
    
    if (n > m) {
        return 1;  /* n must be <= m */
    }
    
    if (k > n) {
        return 1;  /* k must be <= n */
    }
    
    if (m == 0 || n == 0) {
        return 0;  /* Nothing to compute */
    }
    
    /* Initialize Q as m-by-n identity-like matrix */
    /* Q = [I_n; 0_{m-n,n}] initially */
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < m; i++) {
            long idx = ((long)i) + (((long)j) * ((long)lda));
            if (i == j) {
                (__real__ a[idx]) = 1.0F;
                (__imag__ a[idx]) = 0.0F;
            } else {
                (__real__ a[idx]) = 0.0F;
                (__imag__ a[idx]) = 0.0F;
            }
        }
    }
    
    /* Apply Householder reflections in backward order */
    /* H(i) applies to columns i through n-1 */
    for (int i = k - 1; i >= 0; i--) {
        if (((__real__ tau[i]) != 0.0F) || ((__imag__ tau[i]) != 0.0F)) {
            /* Apply H(i) to Q[i:m, i:n] */
            int rows_below = m - i;
            int cols_right = n - i;
            
            if (cols_right > 0) {
                long idx_diag = ((long)i) + (((long)i) * ((long)lda));
                long idx_col = ((long)i) + (((long)i) * ((long)lda));
                clarf_ref('L', 'N', rows_below, cols_right, &a[idx_diag], 1, tau[i],
                          &a[idx_col], lda);
            }
        }
    }
    
    return 0;  /* Success */
}
