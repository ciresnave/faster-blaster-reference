#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * Forward declare LARFG reference implementation
 * Generate Householder reflection from vector
 */
extern void dlarfg_ref(int n, double *alpha, double *x, int incx, double *tau);

/**
 * Forward declare LARF reference implementation
 * Apply Householder reflection to matrix
 */
extern void dlarf_ref(char side, char trans, int m, int n, const double *v, int incv,
                      double tau, double *c, int ldc);

/**
 * DGEQRF - Compute QR factorization of general m-by-n matrix (double precision)
 *
 * Computes a QR factorization of A: A = Q*R
 * where Q is an orthogonal matrix and R is upper triangular.
 *
 * The matrix Q is not stored explicitly but represented via its Householder
 * generators stored in A and the tau vector.
 *
 * Algorithm:
 *  For k = 0 to min(m,n)-1:
 *    1. Generate Householder reflection for column k
 *    2. Apply reflection to remaining columns
 */
FBR_EXPORT int dgeqrf_ref(int m, int n, double *a, int lda, double *tau) {
    
    if (m < 0 || n < 0) {
        return 1;  /* Invalid dimensions */
    }
    
    if (m == 0 || n == 0) {
        return 0;  /* Nothing to compute */
    }
    
    int k = (m < n) ? m : n;
    
    for (int i = 0; i < k; i++) {
        /* Extract the column vector v = [A[i,i], A[i+1,i], ..., A[m-1,i]]
         * Row-major: A[r,i] is at a[r*lda + i], elements have stride lda.
         */
        int nv = m - i;

        long idx_diag = ((long)i * (long)lda) + (long)i;
        long idx_below = (((long)i + 1) * (long)lda) + (long)i;
        dlarfg_ref(nv, &a[idx_diag], &a[idx_below], lda, &tau[i]);

        /* Apply reflection to remaining columns A[i:m, i+1:n] */
        int nc = n - i - 1;
        if (nc > 0) {
            long idx_col = ((long)i * (long)lda) + ((long)i + 1);
            double saved = a[idx_diag];
            a[idx_diag] = 1.0;
            dlarf_ref('L', 'T', nv, nc, &a[idx_diag], lda, tau[i], &a[idx_col], lda);
            a[idx_diag] = saved;
        }
    }
    
    return 0;  /* Success */
}


