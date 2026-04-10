#include <blas_reference.h>

/* ZUNG2L - Generate m-by-n unitary matrix Q from QL factorization (unblocked).
 * Complex double precision. Q = H(1)*H(2)*...*H(k) where H(i) = I - tau*v*v^H. */
LAPACK_KERNEL FBR_EXPORT void zung2l_(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *info) {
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

    for (int j = 0; j < N - K; j++) {
        for (int i = 0; i < M; i++)
            a[i + j * LDA] = 0.0;
        a[(M - N + j) + j * LDA] = 1.0;
    }

    for (int idx = 0; idx < K; idx++) {
        int ii = N - K + idx;
        int rows = M - K + idx + 1;
        a[(rows - 1) + ii * LDA] = 1.0;
        if (ii > 0) {
            for (int j = 0; j < ii; j++) {
                double _Complex dot = 0.0;
                for (int l = 0; l < rows; l++)
                    dot += conj(a[l + ii * LDA]) * a[l + j * LDA];
                work[j] = dot;
            }
            for (int j = 0; j < ii; j++) {
                double _Complex t = tau[idx] * work[j];
                for (int l = 0; l < rows; l++)
                    a[l + j * LDA] -= t * a[l + ii * LDA];
            }
        }
        for (int l = 0; l < rows - 1; l++)
            a[l + ii * LDA] *= -tau[idx];
        a[(rows - 1) + ii * LDA] = 1.0 - tau[idx];
        for (int l = rows; l < M; l++)
            a[l + ii * LDA] = 0.0;
    }
}
