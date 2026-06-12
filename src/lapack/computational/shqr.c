/* shqr - Householder QR with householder representation */
#include <blas_reference.h>
extern void sgeqrf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void shqr_(int *m, int *n, float *h, int *ldh, float *tau, int *info) {
    int lwork = (*n > 1) ? *n : 1;
    float work = 0.0F;

    sgeqrf_(m, n, h, ldh, tau, &work, &lwork, info);
}
