#include <blas_reference.h>

/* CHEGVD - Complex generalized Hermitian eigenvalue (divide-and-conquer variant).
   Reference impl: delegates to CHEGV (QR-based; D&C not implemented). */
extern void chegv_(int *itype, const char *jobz, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *w, float _Complex *work, int *lwork, float *rwork, int *info);

LAPACK_AUX FBR_EXPORT void chegvd_(int *itype, const char *jobz, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    (void)lrwork; (void)iwork; (void)liwork;
    chegv_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info);
}

FBR_EXPORT void chegvd(int *itype, const char *jobz, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    chegvd_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}