#include <blas_reference.h>

/* ZUNGQL - Generate m-by-n unitary matrix Q from QL factorization (blocked).
 * Complex double precision. */
LAPACK_KERNEL FBR_EXPORT void zungql_(int *m, int *n, int *k, double _Complex *a, int *lda,
    const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    int i, j, l;
    double _Complex sum;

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
    if (*m == 0 || *n == 0)
        return;

    for (j = 0; j < *n; j++) {
        for (i = 0; i < *m; i++)
            a[i + j * *lda] = (i == j) ? 1.0 : 0.0;
    }

    for (l = 0; l < *k; l++) {
        if (__real__ tau[l] == 0.0 && __imag__ tau[l] == 0.0)
            continue;

        int row = *m - *k + l;
        if (row < 0 || row >= *m)
            continue;

        double _Complex aii = a[row + l * *lda];
        a[row + l * *lda] = 1.0;

        for (j = l; j < *n; j++) {
            double _Complex vnorm = 0.0;
            for (i = 0; i <= row; i++)
                vnorm += conj(a[i + l * *lda]) * a[i + j * *lda];
            vnorm *= tau[l];
            for (i = 0; i <= row; i++)
                a[i + j * *lda] -= vnorm * a[i + l * *lda];
        }

        a[row + l * *lda] = aii;
    }
    (void)work;
    (void)lwork;
    (void)sum;
}
