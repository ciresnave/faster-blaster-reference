#include <blas_reference.h>

/* ZHEEVX - Selected Hermitian eigenvalues and eigenvectors (complex double).
   Delegates to zheevx_ref. */
extern int zheevx_ref(char jobz, char range, char uplo, int n,
    double _Complex *a, int lda, double vl, double vu, int il, int iu,
    double abstol, int *m, double *w, double _Complex *z, int ldz,
    double _Complex *work, int lwork, double *rwork, int *iwork, int *ifail, int *info);

LAPACK_AUX FBR_EXPORT void zheevx_(const char *jobz, const char *range,
    const char *uplo, int *n, double _Complex *a, int *lda,
    double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
    double *w, double _Complex *z, int *ldz,
    double _Complex *work, int *lwork, double *rwork, int *iwork,
    int *ifail, int *info) {
    int r = zheevx_ref(*jobz, *range, *uplo, *n, a, *lda,
                       *vl, *vu, *il, *iu, *abstol, m, w, z, *ldz,
                       work, *lwork, rwork, iwork, ifail, info);
    if (r != 0 && *info == 0) *info = r;
}

FBR_EXPORT void zheevx(const char *jobz, const char *range,
    const char *uplo, int *n, double _Complex *a, int *lda,
    double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
    double *w, double _Complex *z, int *ldz,
    double _Complex *work, int *lwork, double *rwork, int *iwork,
    int *ifail, int *info) {
    zheevx_(jobz, range, uplo, n, a, lda, vl, vu, il, iu,
            abstol, m, w, z, ldz, work, lwork, rwork, iwork, ifail, info);
}