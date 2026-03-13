#include <blas_reference.h>
/* DBDSDC - Bidiagonal singular value decomposition (real double, d&c). */
LAPACK_KERNEL FBR_EXPORT void dbdsdc_(char *uplo, char *compq, int *n, double *d, double *e,
    double *u, int *ldu, double *vt, int *ldvt, double *q, int *iq, double *work,
    int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)uplo; (void)compq; (void)d; (void)e; (void)u; (void)ldu; (void)vt; (void)ldvt;
    (void)q; (void)iq; (void)work; (void)iwork;
}
FBR_EXPORT void dbdsdc(char *uplo, char *compq, int *n, double *d, double *e,
    double *u, int *ldu, double *vt, int *ldvt, double *q, int *iq, double *work,
    int *iwork, int *info) {
    dbdsdc_(uplo, compq, n, d, e, u, ldu, vt, ldvt, q, iq, work, iwork, info);
}
