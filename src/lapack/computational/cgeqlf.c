#include <blas_reference.h>

extern void cgeql2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void cgeqlf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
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
    int minmn = (*m < *n) ? *m : *n;
    if (work && lwork && *lwork == -1) {
        work[0] = (float)((minmn > 0) ? minmn : 1) + 0.0F * _Complex_I;
        return;
    }
    if (*m <= 0 || *n <= 0) return;
    if (!A || (minmn > 0 && !tau)) {
        return;
    }
    cgeql2_(m, n, A, lda, tau, work, info);
}

