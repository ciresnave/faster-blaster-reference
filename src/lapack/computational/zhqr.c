/* zhqr - Householder QR with householder representation (complex double precision) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zhqr_(int *m, int *n, double _Complex *h, int *ldh, double _Complex *tau, int *info) {
    int lwork = (*n > 1) ? *n : 1;
    double _Complex work = 0.0;

    zgeqrf_(m, n, h, ldh, tau, &work, &lwork, info);
}
