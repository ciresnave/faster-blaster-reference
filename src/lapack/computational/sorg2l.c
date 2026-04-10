#include <blas_reference.h>

/* SORG2L - Generate m-by-n real orthogonal matrix Q from QL factorization (unblocked).
 * Q is defined as the product of k elementary reflectors H(1)*H(2)*...*H(k)
 * as returned by SGEQLF. */
LAPACK_KERNEL FBR_EXPORT void sorg2l_(int *m, int *n, int *k, float *a, int *lda,
    const float *tau, float *work, int *info) {
    if (!m || !n || !k || !info)
        return;
    int M = *m, N = *n, K = *k, LDA = *lda;
    *info = 0;
    if (M < 0) {
        *info = -1;
        return;
    }
    if (N < 0 || N > M) {
        *info = -2;
        return;
    }
    if (K < 0 || K > N) {
        *info = -3;
        return;
    }
    if (LDA < (M > 1 ? M : 1)) {
        *info = -5;
        return;
    }
    if (N == 0)
        return;

    /* Initialize columns 0..N-K-1 to standard basis vectors */
    for (int j = 0; j < N - K; j++) {
        for (int i = 0; i < M; i++)
            a[i + j * LDA] = 0.0F;
        a[(M - N + j) + j * LDA] = 1.0F;
    }

    /* Apply reflectors */
    for (int idx = 0; idx < K; idx++) {
        int ii = N - K + idx;       /* column index */
        int rows = M - K + idx + 1; /* active rows: 0..rows-1 */

        /* Set pivot to 1 for reflector application */
        a[(rows - 1) + ii * LDA] = 1.0F;

        /* Apply H(idx) = I - tau*v*v^T to A(0:rows-1, 0:ii-1) from the left */
        if (ii > 0) {
            for (int j = 0; j < ii; j++) {
                float dot = 0.0F;
                for (int l = 0; l < rows; l++)
                    dot += a[l + ii * LDA] * a[l + j * LDA];
                work[j] = dot;
            }
            for (int j = 0; j < ii; j++) {
                float t = tau[idx] * work[j];
                for (int l = 0; l < rows; l++)
                    a[l + j * LDA] -= t * a[l + ii * LDA];
            }
        }

        /* Scale the reflector column by -tau */
        for (int l = 0; l < rows - 1; l++)
            a[l + ii * LDA] *= -tau[idx];

        /* Set the pivot element */
        a[(rows - 1) + ii * LDA] = 1.0F - tau[idx];

        /* Zero out below pivot */
        for (int l = rows; l < M; l++)
            a[l + ii * LDA] = 0.0F;
    }
}
