#include <blas_reference.h>
#include <math.h>

/*
 * DORG2R - Generate an m-by-n real matrix Q with orthonormal columns
 * defined as the product of k elementary reflectors:
 *   Q = H(1) * H(2) * ... * H(k)
 * The reflectors are stored in the lower triangular part of A (from DGEQRF).
 */
LAPACK_KERNEL FBR_EXPORT void dorg2r_(int *m, int *n, int *k,
                                       double *a, int *lda,
                                       double *tau, double *work, int *info) {
    const int mv   = *m;
    const int nv   = *n;
    const int kv   = *k;
    const int ldav = *lda;
    *info = 0;

    /* Initialize columns k..n-1 to zero, with 1 on diagonal */
    for (int j = kv; j < nv; j++) {
        for (int i = 0; i < mv; i++) {
            a[(size_t)j * (size_t)ldav + (size_t)i] = 0.0;
        }
        if (j < mv) {
            a[(size_t)j * (size_t)ldav + (size_t)j] = 1.0;
        }
    }

    /* Apply reflectors in reverse order to build Q */
    for (int i = kv - 1; i >= 0; i--) {
        double taui  = tau[i];
        double *col_i = a + (size_t)i * (size_t)ldav;  /* column i */
        double saved  = col_i[i];
        col_i[i] = 1.0;

        int ni = mv - i;  /* rows i..m-1 */
        int nj = nv - i - 1;  /* update columns i+1..n-1 */

        if (nj > 0 && taui != 0.0) {
            /* For each column j=i+1..n-1, compute w = v^T * A[i:m-1,j] and update */
            for (int j = 0; j < nj; j++) {
                double *col_j = a + (size_t)(i + 1 + j) * (size_t)ldav + (size_t)i;
                double w = 0.0;
                for (int l = 0; l < ni; l++) w += col_i[i + l] * col_j[l];
                w *= taui;
                for (int l = 0; l < ni; l++) col_j[l] -= col_i[i + l] * w;
            }
        }

        /* Scale col_i[i+1..m-1] by -tau, set col_i[i] = 1-tau, zero col_i[0..i-1] */
        for (int l = i + 1; l < mv; l++) col_i[l] *= -taui;
        col_i[i] = 1.0 - taui;
        for (int l = 0; l < i; l++) col_i[l] = 0.0;

        (void)saved;
    }
    (void)work;
}
