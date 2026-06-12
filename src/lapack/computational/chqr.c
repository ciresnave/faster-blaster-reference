/* chqr - Householder QR with householder representation (complex single precision) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void chqr_(int *m, int *n, float _Complex *h, int *ldh, float _Complex *tau, int *info) {
    int lwork = (*n > 1) ? *n : 1;
    float _Complex work = 0.0F;

    cgeqrf_(m, n, h, ldh, tau, &work, &lwork, info);
}
