#include <blas_reference.h>

/*
 * SORMBR - Apply orthogonal matrix Q or P^T from bidiagonal reduction.
 * If VECT='Q': apply Q stored as Householder vectors in columns of A.
 * If VECT='P': apply P stored as Householder vectors in rows of A.
 */
extern void sormqr_(char *side, char *trans, int *m, int *n, int *k,
                    float *a, int *lda, float *tau, float *c, int *ldc,
                    float *work, int *lwork, int *info);
extern void sormlq_(char *side, char *trans, int *m, int *n, int *k,
                    float *a, int *lda, float *tau, float *c, int *ldc,
                    float *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sormbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, float *a, int *lda,
                                      float *tau, float *c, int *ldc, float *work, int *lwork, int *info) {
    int want_q = (vect[0] == 'Q' || vect[0] == 'q');
    int want_p = (vect[0] == 'P' || vect[0] == 'p');
    int left = (side[0] == 'L' || side[0] == 'l');
    int right = (side[0] == 'R' || side[0] == 'r');
    int trans_ok = (trans[0] == 'N' || trans[0] == 'n' || trans[0] == 'T' || trans[0] == 't');
    int nq = left ? *m : *n;
    int nw = left ? *n : *m;
    int lwkopt = nw > 1 ? nw : 1;

    *info = 0;

    if (!want_q && !want_p) {
        *info = -1;
        return;
    }
    if (!left && !right) {
        *info = -2;
        return;
    }
    if (!trans_ok) {
        *info = -3;
        return;
    }
    if (*m < 0) {
        *info = -4;
        return;
    }
    if (*n < 0) {
        *info = -5;
        return;
    }
    if (*k < 0 || *k > nq) {
        *info = -6;
        return;
    }
    if (*lda < (nq > 1 ? nq : 1)) {
        *info = -8;
        return;
    }
    if (*ldc < (*m > 1 ? *m : 1)) {
        *info = -11;
        return;
    }
    if (*lwork == -1) {
        work[0] = (float)lwkopt;
        return;
    }
    if (*lwork < lwkopt) {
        *info = -13;
        return;
    }

    work[0] = (float)lwkopt;

    if (*m == 0 || *n == 0 || *k == 0) {
        return;
    }

    if (want_q) {
        sormqr_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
    } else {
        sormlq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
    }
}
