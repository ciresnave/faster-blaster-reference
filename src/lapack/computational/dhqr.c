/* dhqr - Double precision Householder QR */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
extern void dgeqrf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void dhqr_(int *m, int *n, double *h, int *ldh, double *tau, int *info) {
    int lwork = (*n > 1) ? *n : 1;
    double work = 0.0;

    dgeqrf_(m, n, h, ldh, tau, &work, &lwork, info);
}
