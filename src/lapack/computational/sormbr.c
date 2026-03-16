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

LAPACK_KERNEL FBR_EXPORT void sormbr_(char *vect, char *side, char *trans,
                                       int *m, int *n, int *k,
                                       float *a, int *lda, float *tau,
                                       float *c, int *ldc,
                                       float *work, int *lwork, int *info) {
    *info = 0;
    if (*m == 0 || *n == 0 || *k == 0) return;

    if (vect[0] == 'Q' || vect[0] == 'q') {
        /* Q is stored in columns of A (QR-style) */
        sormqr_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
    } else {
        /* P is stored in rows of A (LQ-style) */
        sormlq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
    }
}
