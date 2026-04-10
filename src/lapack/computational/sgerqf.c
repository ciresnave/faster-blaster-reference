#include <blas_reference.h>

extern void sgerq2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);

LAPACK_KERNEL FBR_EXPORT void sgerqf_(int *m, int *n, float *a, int *lda,
                           float *tau, float *work, int *lwork, int *info) {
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
        work[0] = (float)((minmn > 0) ? minmn : 1);
        return;
    }

    if (*m == 0 || *n == 0) {
        return;
    }
    if (!a || (minmn > 0 && !tau)) {
        return;
    }

    sgerq2_(m, n, a, lda, tau, work, info);
}
