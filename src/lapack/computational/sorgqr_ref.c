#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>
/**
 * Forward declare LARF reference implementation
 * Apply Householder reflection to matrix
 */
extern void slarf_ref(char side, char trans, int m, int n, const float *v, int incv,
                      float tau, float *c, int ldc);

/**
 * SORGQR - Generate orthogonal matrix Q from QR factorization (single precision)
 *
 * Generates an m-by-n matrix Q with orthonormal columns, which is defined as
 * the first n columns of a product of k elementary reflectors of order m:
 *   Q = H(1) * H(2) * ... * H(k)
 *
 * The Householder vectors and tau values are stored by sgeqrf_ref in the
 * lower triangular part of A and in the tau vector.
 *
 * Algorithm:
 *  1. Initialize Q as identity matrix (or first n columns of identity)
 *  2. Apply Householder reflections in reverse order (backward): H(k), H(k-1), ..., H(1)
 */
FBR_EXPORT int sorgqr_ref(int m, int n, int k, float *a, int lda, const float *tau) {

    if (m < 0 || n < 0 || k < 0) {
        return 1;
    }
    if (n > m || k > n) {
        return 1;
    }
    if (m == 0 || n == 0) {
        return 0;
    }

    /* Save the sub-diagonal Householder vector elements before overwriting a.
     * sgeqrf_ref stores v[l] for l=1..m-i-1 at a[(i+1+l)*lda + i] (stride lda).
     * We copy each vector's sub-diagonal part into a contiguous buffer.
     */
    float **vecs = (float **)malloc((size_t)k * sizeof(float *));
    if (!vecs)
        return -1;
    for (int i = 0; i < k; i++) {
        int vlen = m - i - 1;
        vecs[i] = (float *)malloc((size_t)(vlen > 0 ? vlen : 1) * sizeof(float));
        if (!vecs[i]) {
            for (int j = 0; j < i; j++)
                free(vecs[j]);
            free(vecs);
            return -1;
        }
        for (int l = 0; l < vlen; l++)
            vecs[i][l] = a[(i + 1 + l) * lda + i];
    }

    /* Initialize a to the first n columns of m×n identity (row-major) */
    for (int r = 0; r < m; r++)
        for (int c = 0; c < n; c++)
            a[r * lda + c] = (r == c) ? 1.0F : 0.0F;

    /* Apply H(k-1), H(k-2), ..., H(0) to build Q.
     * H(i) = I - tau[i] * v_i * v_i^T  where v_i has implicit leading 1.
     */
    for (int i = k - 1; i >= 0; i--) {
        if (tau[i] == 0.0F)
            continue;

        int rows_here = m - i;
        int cols_here = n - i;
        if (cols_here <= 0)
            continue;

        int vlen = m - i - 1;
        float *v = (float *)malloc((size_t)rows_here * sizeof(float));
        if (!v) {
            for (int j = 0; j < k; j++)
                free(vecs[j]);
            free(vecs);
            return -1;
        }
        v[0] = 1.0F;
        for (int l = 0; l < vlen; l++)
            v[l + 1] = vecs[i][l];

        slarf_ref('L', 'N', rows_here, cols_here, v, 1, tau[i], &a[i * lda + i], lda);

        free(v);
    }

    for (int i = 0; i < k; i++)
        free(vecs[i]);
    free(vecs);
    return 0;
}


