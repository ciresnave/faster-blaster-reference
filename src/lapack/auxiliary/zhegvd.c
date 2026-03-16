#include <blas_reference.h>

/* ZHEGVD - Double complex generalized Hermitian eigenvalue (D&C variant).
   Reference impl: delegates to ZHEGV. */
extern void zhegv_(int *itype, const char *jobz, const char *uplo,
    int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *w, double _Complex *work, int *lwork, double *rwork, int *info);

LAPACK_AUX FBR_EXPORT void zhegvd_(int *itype, const char *jobz, const char *uplo,
    int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *w, double _Complex *work, int *lwork, double *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    (void)lrwork; (void)iwork; (void)liwork;
    zhegv_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info);
}

FBR_EXPORT void zhegvd(int *itype, const char *jobz, const char *uplo,
    int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *w, double _Complex *work, int *lwork, double *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    zhegvd_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}