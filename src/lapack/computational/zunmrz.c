#include <blas_reference.h>

/* ZUNMRZ - Reference implementation delegates to the unblocked kernel. */
LAPACK_KERNEL FBR_EXPORT void zunmrz_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc,
    double _Complex *work, int *lwork, int *info) {
    int left;
    int nw;
    int lquery;

    if (!m || !n || !k || !l || !lda || !ldc || !lwork || !info) {
        return;
    }

    *info = 0;
    left = side != NULL && (*side == 'L' || *side == 'l');
    nw = left ? *n : *m;
    if (nw < 1) {
        nw = 1;
    }
    lquery = *lwork == -1;

    if ((!left) && !(side != NULL && (*side == 'R' || *side == 'r'))) {
        *info = -1;
    } else if (!(trans != NULL && (*trans == 'N' || *trans == 'n' || *trans == 'C' || *trans == 'c'))) {
        *info = -2;
    } else if (*m < 0) {
        *info = -3;
    } else if (*n < 0) {
        *info = -4;
    } else if (*k < 0 || *k > (left ? *m : *n)) {
        *info = -5;
    } else if (*l < 0 || (left ? *l > *m : *l > *n)) {
        *info = -6;
    } else if (*lda < ((*k > 0) ? *k : 1)) {
        *info = -8;
    } else if (*ldc < ((*m > 0) ? *m : 1)) {
        *info = -11;
    } else if (!lquery && *lwork < nw) {
        *info = -13;
    }

    if (work != NULL) {
        work[0] = (double _Complex)nw;
    }
    if (*info != 0 || lquery || *m == 0 || *n == 0) {
        return;
    }

    zunmr3_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info);
}
