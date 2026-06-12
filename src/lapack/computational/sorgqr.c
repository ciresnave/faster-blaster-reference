/* sorgqr - Generate orthogonal matrix Q from QR factorization (single
 * precision) */
#include <blas_reference.h>
#include <string.h>

LAPACK_KERNEL FBR_EXPORT void sorgqr_(const int *m, const int *n, const int *k, float *A, const int *lda,
             const float *tau, float *work, const int *lwork, int *info) {
    int i, j, l;
    int min_lwork;

    *info = 0;

    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0 || *n > *m) {
        *info = -2;
        return;
    }
    if (*k < 0 || *k > *n) {
        *info = -3;
        return;
    }
    if (*lda < (*m > 1 ? *m : 1)) {
        *info = -5;
        return;
    }
    min_lwork = (*n > 1 ? *n : 1);
    if (*lwork == -1) {
        work[0] = (float)min_lwork;
        return;
    }
    if (*lwork < min_lwork) {
        *info = -8;
        return;
    }
    if (*m == 0 || *n == 0)
        return;

    /* Initialize columns k..n-1 to standard basis vectors */
    for (j = *k; j < *n; j++) {
        for (i = 0; i < *m; i++)
            A[i + j * *lda] = (i == j) ? 1.0f : 0.0f;
    }

    /* Apply Householder reflectors from right to left */
    for (l = *k - 1; l >= 0; l--) {
        for (i = 0; i < l; i++)
            A[i + l * *lda] = 0.0f;

        A[l + l * *lda] = 1.0f;

        if (tau[l] == 0.0f)
            continue;

        /* Apply H_l to columns l+1..n-1 (safe: doesn't touch v in column l) */
        for (j = l + 1; j < *n; j++) {
            float dot = A[l + j * *lda];
            for (i = l + 1; i < *m; i++)
                dot += A[i + l * *lda] * A[i + j * *lda];
            dot *= tau[l];
            A[l + j * *lda] -= dot;
            for (i = l + 1; i < *m; i++)
                A[i + j * *lda] -= dot * A[i + l * *lda];
        }

        /* Apply H_l to column l: H*e_l = [1-tau, -tau*v[1], ..., -tau*v[m-l-1]]^T */
        A[l + l * *lda] = 1.0f - tau[l];
        for (i = l + 1; i < *m; i++)
            A[i + l * *lda] *= -tau[l];
    }
}
