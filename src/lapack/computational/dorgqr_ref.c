#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>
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
FBR_EXPORT int dorgqr_ref(int m, int n, int k, double *a, int lda, const double *tau) {

    if (m < 0 || n < 0 || k < 0)
        return 1;
    if (n > m || k > n)
        return 1;
    if (m == 0 || n == 0)
        return 0;

    double **vecs = malloc((size_t)k * sizeof(double *));
    if (!vecs)
        return -1;
    for (int i = 0; i < k; i++) {
        int vlen = m - i - 1;
        vecs[i] = malloc((size_t)(vlen > 0 ? vlen : 1) * sizeof(double));
        if (!vecs[i]) {
            for (int j = 0; j < i; j++)
                free(vecs[j]);
            free(vecs);
            return -1;
        }
        for (int l = 0; l < vlen; l++)
            vecs[i][l] = a[(i + 1 + l) * lda + i];
    }

    for (int r = 0; r < m; r++)
        for (int c = 0; c < n; c++)
            a[r * lda + c] = (r == c) ? 1.0 : 0.0;

    for (int i = k - 1; i >= 0; i--) {
        if (tau[i] == 0.0)
            continue;
        int rows_here = m - i;
        int cols_here = n - i;
        if (cols_here <= 0)
            continue;
        int vlen = m - i - 1;
        double *v = malloc((size_t)rows_here * sizeof(double));
        if (!v) {
            for (int j = 0; j < k; j++)
                free(vecs[j]);
            free(vecs);
            return -1;
        }
        v[0] = 1.0;
        for (int l = 0; l < vlen; l++)
            v[l + 1] = vecs[i][l];
        dlarf_ref('L', 'N', rows_here, cols_here, v, 1, tau[i], &a[i * lda + i], lda);
        free(v);
    }

    for (int i = 0; i < k; i++)
        free(vecs[i]);
    free(vecs);
    return 0;
}
