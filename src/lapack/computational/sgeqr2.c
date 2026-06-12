/* sgeqr2 - QR factorization (level 2, single precision)
 * Computes QR factorization of m-by-n matrix A = Q * R
 * R is stored in upper triangle, Householder reflectors in columns */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void sgeqr2_(const int *m, const int *n, float *A, const int *lda, float *tau, float *work,
                                      int *info) {
    int mm = *m;
    int nn = *n;
    int lda_val = *lda;

    (void)work;

    *info = 0;
    if (mm < 0) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (lda_val < ((mm > 0) ? mm : 1)) {
        *info = -4;
        return;
    }

    int k_max = (mm < nn) ? mm : nn;
    if (k_max == 0)
        return;

    // QR factorization using Householder reflections
    for (int k = 0; k < k_max; k++) {
        // Compute norm of column k below diagonal
        float norm = 0.0f;
        for (int i = k; i < mm; i++) {
            float val = A[i + k * lda_val];
            norm += val * val;
        }
        norm = sqrtf(norm);

        if (norm < 1e-7f) {
            if (tau) {
                tau[k] = 0.0f;
            }
            continue;
        }

        // Compute Householder reflection
        float akk = A[k + k * lda_val];
        float alpha = (akk >= 0) ? -norm : norm;
        float tau_value = (alpha - akk) / alpha;

        if (tau) {
            tau[k] = tau_value;
        }

        // Scale column k
        for (int i = k; i < mm; i++) {
            A[i + k * lda_val] /= (akk - alpha);
        }
        A[k + k * lda_val] = alpha;

        // Apply reflection to remaining columns
        for (int j = k + 1; j < nn; j++) {
            float dot = 0.0f;
            for (int i = k; i < mm; i++) {
                dot += A[i + k * lda_val] * A[i + j * lda_val];
            }
            dot *= tau_value;

            for (int i = k; i < mm; i++) {
                A[i + j * lda_val] -= dot * A[i + k * lda_val];
            }
        }
    }
}
