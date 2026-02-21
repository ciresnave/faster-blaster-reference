#include "../include/complex_math_builtins.h"
/**
 * Forward declare LARF reference implementation
 * Apply Householder reflection to matrix
 */
extern void dlarf_ref(char side, char trans, int m, int n, const double *v, int incv,
                      double tau, double *c, int ldc);

/**
 * DORGQR - Generate orthogonal matrix Q from QR factorization (double precision)
 *
 * Generates an m-by-n matrix Q with orthonormal columns, which is defined as
 * the first n columns of a product of k elementary reflectors of order m:
 *   Q = H(1) * H(2) * ... * H(k)
 *
 * The Householder vectors and tau values are stored by dgeqrf_ref in the
 * lower triangular part of A and in the tau vector.
 *
 * Algorithm:
 *  1. Initialize Q as identity matrix (or first n columns of identity)
 *  2. Apply Householder reflections in reverse order (backward): H(k), H(k-1), ..., H(1)
 */
int dorgqr_ref(int m, int n, int k, double *a, int lda, const double *tau) {
    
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
            a[idx] = (i == j) ? 1.0 : 0.0;
        }
    }
    
    /* Apply Householder reflections in backward order */
    /* H(i) applies to columns i through n-1 */
    for (int i = k - 1; i >= 0; i--) {
        if (tau[i] != 0.0) {
            /* Apply H(i) to Q[i:m, i:n] */
            int rows_below = m - i;
            int cols_right = n - i;
            
            if (cols_right > 0) {
                long idx_diag = ((long)i) + (((long)i) * ((long)lda));
                long idx_col = ((long)i) + (((long)i) * ((long)lda));
                dlarf_ref('L', 'N', rows_below, cols_right, &a[idx_diag], 1, tau[i],
                          &a[idx_col], lda);
            }
        }
    }
    
    return 0;  /* Success */
}


