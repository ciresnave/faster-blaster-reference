#include <blas_reference.h>

extern void dgerq2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);

LAPACK_KERNEL FBR_EXPORT void dgerqf_(int *m, int *n, double *A, int *lda, double *tau,
             double *work, int *lwork, int *info) {
    int minmn;

    if (!m || !n || !lda || !info) {
        return;
    }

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
        work[0] = (double)((minmn > 0) ? minmn : 1);
        return;
    }

    if (*m == 0 || *n == 0) {
        return;
    }
    if (!A || (minmn > 0 && !tau)) {
        return;
    }

    dgerq2_(m, n, A, lda, tau, work, info);
}
