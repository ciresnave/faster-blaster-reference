#include <blas_reference.h>

/* ZGESDD - Complex double-precision SVD using divide-and-conquer.
   Delegates to zgesdd_ref (reference implementation in drivers). */
extern int zgesdd_ref(char jobz, int m, int n, double _Complex *a, int lda,
    double *s, double _Complex *u, int ldu, double _Complex *vt, int ldvt,
    double _Complex *work, int lwork, int *iwork, int *info);

LAPACK_AUX FBR_EXPORT void zgesdd_(const char *jobz, int *m, int *n,
    double _Complex *a, int *lda, double *s,
    double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
    double _Complex *work, int *lwork, double *rwork, int *iwork, int *info) {
    (void)rwork;  /* reference impl doesn't need real workspace */
    int r = zgesdd_ref(*jobz, *m, *n, a, *lda, s, u, *ldu, vt, *ldvt,
                       work, *lwork, iwork, info);
    if (r != 0 && *info == 0) *info = r;
}

FBR_EXPORT void zgesdd(const char *jobz, int *m, int *n,
    double _Complex *a, int *lda, double *s,
    double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
    double _Complex *work, int *lwork, double *rwork, int *iwork, int *info) {
    zgesdd_(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info);
}