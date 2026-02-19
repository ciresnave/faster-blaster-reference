#include <complex.h>
#include <math.h>

/**
 * Forward declare LARFG reference implementation
 * Generate Householder reflection from vector
 */
extern void zlarfg_ref(int n, double _Complex *alpha, double _Complex *x, int incx, double _Complex *tau);

/**
 * Forward declare LARF reference implementation
 * Apply Householder reflection to matrix
 */
extern void zlarf_ref(char side, char trans, int m, int n, const double _Complex *v, int incv,
                      double _Complex tau, double _Complex *c, int ldc);

/**
 * ZGEQRF - Compute QR factorization of general m-by-n matrix (complex double precision)
 *
 * Computes a QR factorization of A: A = Q*R
 * where Q is a unitary matrix and R is upper triangular.
 *
 * The matrix Q is not stored explicitly but represented via its Householder
 * generators stored in A and the tau vector.
 *
 * Algorithm:
 *  For k = 0 to min(m,n)-1:
 *    1. Generate Householder reflection for column k
 *    2. Apply reflection to remaining columns
 */
int zgeqrf_ref(int m, int n, double _Complex *a, int lda, double _Complex *tau) {
    
    if (m < 0 || n < 0) {
        return 1;  /* Invalid dimensions */
    }
    
    if (m == 0 || n == 0) {
        return 0;  /* Nothing to compute */
    }
    
    int k = (m < n) ? m : n;
    
    for (int i = 0; i < k; i++) {
        /* Extract the vector v = [A[i,i], A[i+1,i], ..., A[m-1,i]] */
        int nv = m - i;
        
        /* Apply Householder reflection using LARFG */
        long idx_diag = ((long)i) + (((long)i) * ((long)lda));
        long idx_below = ((long)i + 1) + (((long)i) * ((long)lda));
        zlarfg_ref(nv, &a[idx_diag], &a[idx_below], 1, &tau[i]);
        
        /* Apply reflection to remaining columns A[i:m, i+1:n] */
        int nc = n - i - 1;
        if (nc > 0) {
            long idx_col = ((long)i) + ((((long)i + 1) * ((long)lda)));
            zlarf_ref('L', 'T', nv, nc, &a[idx_diag], 1, tau[i],
                      &a[idx_col], lda);
        }
    }
    
    return 0;  /* Success */
}
