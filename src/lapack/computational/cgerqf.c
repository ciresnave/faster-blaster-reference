#include <blas_reference.h>

extern void cgerq2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

/* CGERQF - RQ factorization (complex single precision, blocked wrapper). */
LAPACK_KERNEL FBR_EXPORT void cgerqf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    int minmn;

    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m < 0) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < ((*m > 0) ? *m : 1)) {
        *info = -4;
        return;
    }
    minmn = (*m < *n) ? *m : *n;
    if (work && lwork && *lwork == -1) {
        work[0] = (float)((minmn > 0) ? minmn : 1) + 0.0F * _Complex_I;
        return;
    }
    if (*m == 0 || *n == 0)
        return;
    if (!A || (minmn > 0 && !tau)) {
        return;
    }
    cgerq2_(m, n, A, lda, tau, work, info);
}
