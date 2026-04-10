#include <blas_reference.h>

extern void zgerq2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info);

/* ZGERQF - RQ factorization (complex double precision, blocked wrapper). */
LAPACK_KERNEL FBR_EXPORT void zgerqf_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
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
        work[0] = (double)((minmn > 0) ? minmn : 1) + 0.0 * _Complex_I;
        return;
    }
    if (*m == 0 || *n == 0)
        return;
    if (!A || (minmn > 0 && !tau)) {
        return;
    }
    zgerq2_(m, n, A, lda, tau, work, info);
}
