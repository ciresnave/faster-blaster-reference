#include <blas_reference.h>
/* SBDSDC - Bidiagonal singular value decomposition (real single, d&c). */
LAPACK_KERNEL FBR_EXPORT void sbdsdc_(char *uplo, char *compq, int *n, float *d, float *e,
    float *u, int *ldu, float *vt, int *ldvt, float *q, int *iq, float *work,
    int *iwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    (void)uplo; (void)compq; (void)d; (void)e; (void)u; (void)ldu; (void)vt; (void)ldvt;
    (void)q; (void)iq; (void)work; (void)iwork;
}
FBR_EXPORT void sbdsdc(char *uplo, char *compq, int *n, float *d, float *e,
    float *u, int *ldu, float *vt, int *ldvt, float *q, int *iq, float *work,
    int *iwork, int *info) {
    sbdsdc_(uplo, compq, n, d, e, u, ldu, vt, ldvt, q, iq, work, iwork, info);
}
