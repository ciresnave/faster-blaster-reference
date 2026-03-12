#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * Forward declare LARFG reference implementation
 * Generate Householder reflection from vector
 */
extern void slarfg_ref(int n, float *alpha, float *x, int incx, float *tau);

/**
 * Forward declare LARF reference implementation
 * Apply Householder reflection to matrix
 */
extern void slarf_ref(char side, char trans, int m, int n, const float *v, int incv,
                      float tau, float *c, int ldc);

/**
 * SGEQRF - Compute QR factorization of general m-by-n matrix (single precision)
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
FBR_EXPORT int sgeqrf_ref(int m, int n, float *a, int lda, float *tau) {
    
    if (m < 0 || n < 0) {
        return 1;  /* Invalid dimensions */
    }
    
    if (m == 0 || n == 0) {
        return 0;  /* Nothing to compute */
    }
    
    int k = (m < n) ? m : n;
    
    for (int i = 0; i < k; i++) {
        /* Extract the column vector v = [A[i,i], A[i+1,i], ..., A[m-1,i]]
         * Row-major: A[r,i] is at a[r*lda + i], so elements have stride lda.
         */
        int nv = m - i;

        /* Apply Householder reflection using LARFG.
         * Diagonal element: A[i,i] = a[i*lda + i]
         * Sub-diagonal start: A[i+1,i] = a[(i+1)*lda + i]
         * Stride between column elements in row-major storage = lda.
         */
        long idx_diag = ((long)i * (long)lda) + (long)i;
        long idx_below = (((long)i + 1) * (long)lda) + (long)i;
        slarfg_ref(nv, &a[idx_diag], &a[idx_below], lda, &tau[i]);

        /* Apply reflection to remaining columns A[i:m, i+1:n].
         * Sub-matrix starts at A[i, i+1] = a[i*lda + (i+1)].
         * Householder vector v starts at A[i,i] with stride lda (column).
         */
        int nc = n - i - 1;
        if (nc > 0) {
            long idx_col = ((long)i * (long)lda) + ((long)i + 1);
            /* Save diagonal (= beta), set to 1 for v[0]=1, apply, then restore. */
            float saved = a[idx_diag];
            a[idx_diag] = 1.0F;
            slarf_ref('L', 'T', nv, nc, &a[idx_diag], lda, tau[i], &a[idx_col], lda);
            a[idx_diag] = saved;
        }
    }
    
    return 0;  /* Success */
}


