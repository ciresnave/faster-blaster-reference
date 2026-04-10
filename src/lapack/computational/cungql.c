#include <blas_reference.h>

/* CUNGQL - Generate m-by-n unitary matrix Q from QL factorization (blocked).
 * Complex single precision. Calls CUNG2L for unblocked computation. */
LAPACK_KERNEL FBR_EXPORT void cungql_(int *m, int *n, int *k, float _Complex *a, int *lda,
    const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    int i, j, l;
    float _Complex sum;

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

    /* Initialize Q to identity */
    for (j = 0; j < *n; j++) {
        for (i = 0; i < *m; i++)
            a[i + j * *lda] = (i == j) ? 1.0F : 0.0F;
    }

    /* Generate Q from elementary reflectors in QL form */
    for (l = 0; l < *k; l++) {
        if (__real__ tau[l] == 0.0F && __imag__ tau[l] == 0.0F)
            continue;

        int row = *m - *k + l;
        if (row < 0 || row >= *m)
            continue;

        float _Complex aii = a[row + l * *lda];
        a[row + l * *lda] = 1.0F;

        for (j = l; j < *n; j++) {
            float _Complex vnorm = 0.0F;
            for (i = 0; i <= row; i++)
                vnorm += conjf(a[i + l * *lda]) * a[i + j * *lda];
            vnorm *= tau[l];
            for (i = 0; i <= row; i++)
                a[i + j * *lda] -= vnorm * a[i + l * *lda];
        }

        a[row + l * *lda] = aii;
    }
    (void)work;
    (void)lwork;
}
