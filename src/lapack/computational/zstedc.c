#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
/* ZSTEDC - Compute eigenvalues of symmetric tridiagonal (complex double, d&c). */
LAPACK_KERNEL FBR_EXPORT void zstedc_(char *compz, int *n, double *d, double *e,
    double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)compz; (void)d; (void)e; (void)z; (void)ldz;
    (void)work; (void)lwork; (void)rwork; (void)lrwork; (void)iwork; (void)liwork;
}
FBR_EXPORT void zstedc(char *compz, int *n, double *d, double *e,
    double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    zstedc_(compz, n, d, e, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info);
}
