/* ZPOEVX - compatibility alias to ZHEEVX. */
#include <blas_reference.h>

extern void zheevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *lda,
                    double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z,
                    int *ldz, double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail, int *info);

LAPACK_KERNEL FBR_EXPORT void zpoevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                                      int *lda, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
                                      double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork,
                                      double *rwork, int *iwork, int *ifail, int *info) {
    zheevx_(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, rwork, iwork, ifail, info);
}
