#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>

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
FBR_EXPORT int cungqr_ref(int m, int n, int k, float _Complex *a, int lda, const float _Complex *tau) {

    if (m < 0 || n < 0 || k < 0)
        return 1;
    if (n > m || k > n)
        return 1;
    if (m == 0 || n == 0)
        return 0;

    float _Complex **vecs = malloc((size_t)k * sizeof(float _Complex *));
    if (!vecs)
        return -1;
    for (int i = 0; i < k; i++) {
        int vlen = m - i - 1;
        vecs[i] = malloc((size_t)(vlen > 0 ? vlen : 1) * sizeof(float _Complex));
        if (!vecs[i]) {
            for (int j = 0; j < i; j++)
                free(vecs[j]);
            free(vecs);
            return -1;
        }
        for (int l = 0; l < vlen; l++)
            vecs[i][l] = a[(i + 1 + l) * lda + i];
    }

    for (int r = 0; r < m; r++) {
        for (int c = 0; c < n; c++) {
            __real__(a[r * lda + c]) = (r == c) ? 1.0F : 0.0F;
            __imag__(a[r * lda + c]) = 0.0F;
        }
    }

    for (int i = k - 1; i >= 0; i--) {
        if (__real__(tau[i]) == 0.0F && __imag__(tau[i]) == 0.0F)
            continue;
        int rows_here = m - i;
        int cols_here = n - i;
        if (cols_here <= 0)
            continue;
        int vlen = m - i - 1;
        float _Complex *v = malloc((size_t)rows_here * sizeof(float _Complex));
        if (!v) {
            for (int j = 0; j < k; j++)
                free(vecs[j]);
            free(vecs);
            return -1;
        }
        __real__(v[0]) = 1.0F;
        __imag__(v[0]) = 0.0F;
        for (int l = 0; l < vlen; l++)
            v[l + 1] = vecs[i][l];
        /* LAPACK CUNGQR applies H†=I-conj(tau)*v*v^H, so conjugate tau */
        float _Complex tau_conj;
        __real__(tau_conj) = __real__(tau[i]);
        __imag__(tau_conj) = -__imag__(tau[i]);
        clarf_ref('L', 'N', rows_here, cols_here, v, 1, tau_conj, &a[i * lda + i], lda);
        free(v);
    }

    for (int i = 0; i < k; i++)
        free(vecs[i]);
    free(vecs);
    return 0;
}

