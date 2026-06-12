#include <blas_reference.h>

extern int cunmqr_ref(const char *side, const char *trans, int m, int n, int k, const float _Complex *a, int lda,
                      const float _Complex *tau, float _Complex *c, int ldc, float _Complex *work, int lwork,
                      int *info);

LAPACK_KERNEL FBR_EXPORT void cunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
                                      const float _Complex *a, int *lda, const float _Complex *tau, float _Complex *c,
                                      int *ldc, float _Complex *work, int *lwork, int *info) {
    int is_left;
    int nq;
    int nw;
    int required_lda;
    int required_ldc;
    int required_lwork;

    *info = 0;
    if (!side || (*side != 'L' && *side != 'l' && *side != 'R' && *side != 'r')) {
        *info = -1;
        return;
    }
    if (!trans || (*trans != 'N' && *trans != 'n' && *trans != 'C' && *trans != 'c')) {
        *info = -2;
        return;
    }

    is_left = (*side == 'L' || *side == 'l');
    nq = is_left ? *m : *n;
    nw = is_left ? *n : *m;
    required_lda = (nq > 1) ? nq : 1;
    required_ldc = (*m > 1) ? *m : 1;
    required_lwork = (nw > 1) ? nw : 1;

    if (*m < 0) {
        *info = -3;
        return;
    }
    if (*n < 0) {
        *info = -4;
        return;
    }
    if (*k < 0 || *k > nq) {
        *info = -5;
        return;
    }
    if (*lda < required_lda) {
        *info = -7;
        return;
    }
    if (*ldc < required_ldc) {
        *info = -10;
        return;
    }
    if (*lwork == -1) {
        if (work) {
            work[0] = (float _Complex)required_lwork;
        }
        return;
    }
    if (*lwork < required_lwork) {
        *info = -12;
        return;
    }
    if (*m == 0 || *n == 0 || *k == 0) {
        return;
    }

    cunmqr_ref(side, trans, *m, *n, *k, a, *lda, tau, c, *ldc, work, *lwork, info);
}
