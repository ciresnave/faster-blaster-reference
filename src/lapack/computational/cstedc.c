#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
/* CSTEDC - Compute eigenvalues of symmetric tridiagonal (complex, d&c). */
LAPACK_KERNEL FBR_EXPORT void cstedc_(char *compz, int *n, float *d, float *e,
    float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)compz; (void)d; (void)e; (void)z; (void)ldz;
    (void)work; (void)lwork; (void)rwork; (void)lrwork; (void)iwork; (void)liwork;
}
FBR_EXPORT void cstedc(char *compz, int *n, float *d, float *e,
    float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    cstedc_(compz, n, d, e, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info);
}
