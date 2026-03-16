#include <blas_reference.h>

/* ZHEGVX - Generalized Hermitian eigenvalues with range selection (complex double).
   Delegates to zhegvx_ref. */
extern int zhegvx_ref(int itype, char jobz, char range, char uplo,
    int n, double _Complex *a, int lda, double _Complex *b, int ldb,
    double vl, double vu, int il, int iu, double abstol, int *m, double *w,
    double _Complex *z, int ldz, double _Complex *work, int lwork,
    double *rwork, int *iwork, int *ifail, int *info);

LAPACK_AUX FBR_EXPORT void zhegvx_(int *itype, const char *jobz,
    const char *range, const char *uplo, int *n,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
    double *w, double _Complex *z, int *ldz,
    double _Complex *work, int *lwork, double *rwork, int *iwork,
    int *ifail, int *info) {
    int r = zhegvx_ref(*itype, *jobz, *range, *uplo, *n, a, *lda, b, *ldb,
                       *vl, *vu, *il, *iu, *abstol, m, w, z, *ldz,
                       work, *lwork, rwork, iwork, ifail, info);
    if (r != 0 && *info == 0) *info = r;
}

FBR_EXPORT void zhegvx(int *itype, const char *jobz,
    const char *range, const char *uplo, int *n,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
    double *w, double _Complex *z, int *ldz,
    double _Complex *work, int *lwork, double *rwork, int *iwork,
    int *ifail, int *info) {
    zhegvx_(itype, jobz, range, uplo, n, a, lda, b, ldb,
            vl, vu, il, iu, abstol, m, w, z, ldz,
            work, lwork, rwork, iwork, ifail, info);
}