/* dorgqr - Generate orthogonal matrix Q from QR factorization (double
 * precision) */
#include <blas_reference.h>
#include <string.h>

LAPACK_KERNEL FBR_EXPORT void dorgqr_(const int *m, const int *n, const int *k, double *A,
             const int *lda, const double *tau, double *work, const int *lwork,
             int *info) {
    int i, j, l;
    int min_lwork;

    *info = 0;

    /* Validate inputs */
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
        work[0] = (double)min_lwork;
        return;
    }
    if (*lwork < min_lwork) {
        *info = -8;
        return;
    }
    if (*m == 0 || *n == 0)
        return;

    /* Initialize columns k..n-1 to standard basis vectors (no reflector applied) */
    for (j = *k; j < *n; j++) {
        for (i = 0; i < *m; i++)
            A[i + j * *lda] = (i == j) ? 1.0 : 0.0;
    }

    /* Apply Householder reflectors from right to left (column k-1 down to 0) */
    for (l = *k - 1; l >= 0; l--) {
        /* Zero elements above diagonal in column l */
        for (i = 0; i < l; i++)
            A[i + l * *lda] = 0.0;

        /* Set leading 1 for the Householder vector v */
        A[l + l * *lda] = 1.0;

        if (tau[l] == 0.0)
            continue;

        /* Apply H_l = I - tau[l] * v * v^T to A[l:m, l+1:n] first (safe: doesn't touch v) */
        for (j = l + 1; j < *n; j++) {
            double dot = A[l + j * *lda];
            for (i = l + 1; i < *m; i++)
                dot += A[i + l * *lda] * A[i + j * *lda];
            dot *= tau[l];
            A[l + j * *lda] -= dot;
            for (i = l + 1; i < *m; i++)
                A[i + j * *lda] -= dot * A[i + l * *lda];
        }

        /* Apply H_l to column l: H*e_l = [1-tau, -tau*v[1], ..., -tau*v[m-l-1]]^T */
        A[l + l * *lda] = 1.0 - tau[l];
        for (i = l + 1; i < *m; i++)
            A[i + l * *lda] *= -tau[l];
    }
}
