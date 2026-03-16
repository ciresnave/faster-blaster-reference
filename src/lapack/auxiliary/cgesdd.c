#include <blas_reference.h>

/* CGESDD - Complex single-precision SVD using divide-and-conquer.
   Delegates to cgesdd_ref (reference implementation in drivers). */
extern int cgesdd_ref(char jobz, int m, int n, float _Complex *a, int lda,
    float *s, float _Complex *u, int ldu, float _Complex *vt, int ldvt,
    float _Complex *work, int lwork, int *iwork, int *info);

LAPACK_AUX FBR_EXPORT void cgesdd_(const char *jobz, int *m, int *n,
    float _Complex *a, int *lda, float *s,
    float _Complex *u, int *ldu, float _Complex *vt, int *ldvt,
    float _Complex *work, int *lwork, float *rwork, int *iwork, int *info) {
    (void)rwork;  /* reference impl doesn't need real workspace */
    int r = cgesdd_ref(*jobz, *m, *n, a, *lda, s, u, *ldu, vt, *ldvt,
                       work, *lwork, iwork, info);
    if (r != 0 && *info == 0) *info = r;
}

FBR_EXPORT void cgesdd(const char *jobz, int *m, int *n,
    float _Complex *a, int *lda, float *s,
    float _Complex *u, int *ldu, float _Complex *vt, int *ldvt,
    float _Complex *work, int *lwork, float *rwork, int *iwork, int *info) {
    cgesdd_(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info);
}