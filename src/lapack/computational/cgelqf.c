#include <blas_reference.h>

/* CGELQF - Blocked LQ factorization (complex single precision).
   Calls cgelq2_ for the actual computation. */
extern void cgelq2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void cgelqf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !tau || !info)
        return;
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
    if (work && lwork && *lwork == -1) {
        work[0] = 1.0f + 0.0f * _Complex_I;
        return;
    }
    if (*m <= 0 || *n <= 0) return;
    if (!A)
        return;
    /* For reference implementation, use unblocked algorithm */
    cgelq2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}
