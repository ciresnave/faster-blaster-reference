#include <blas_reference.h>

/*
 * CUNMTR - Apply unitary matrix Q from CHETRD (Hessenberg/tridiagonal reduction)
 * to a matrix C. Q is accumulated Householder reflectors.
 *
 * Delegates to cunmtr_ref from the eigenvalue directory.
 * The _ref version uses value parameters; this wrapper converts pointer params.
 */
int cunmtr_ref(char side, char uplo, char trans, int m, int n,
               float _Complex *a, int lda, const float _Complex *tau,
               float _Complex *c, int ldc, float _Complex *work,
               int lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cunmtr_(char *side, char *uplo, char *trans,
                                       int *m, int *n,
                                       float _Complex *a, int *lda,
                                       float _Complex *tau,
                                       float _Complex *c, int *ldc,
                                       float _Complex *work, int *lwork,
                                       int *info) {
    cunmtr_ref(*side, *uplo, *trans, *m, *n, a, *lda, tau, c, *ldc,
               work, *lwork, info);
}
