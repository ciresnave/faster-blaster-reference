#include <blas_reference.h>
#include <math.h>

/* ZHEEVD - Double complex Hermitian eigenvalue via divide-and-conquer.
   Reference impl: delegates to ZHEEV (QR iteration, always correct). */
extern void zheev_(const char *jobz, const char *uplo, int *n,
    double _Complex *a, int *lda, double *w,
    double _Complex *work, int *lwork, double *rwork, int *info);

LAPACK_AUX FBR_EXPORT void zheevd_(const char *jobz, const char *uplo, int *n,
    double _Complex *a, int *lda, double *w,
    double _Complex *work, int *lwork,
    double *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    /* Reference: D&C algorithm not implemented; use QR iteration via ZHEEV */
    (void)lrwork; (void)iwork; (void)liwork;
    zheev_(jobz, uplo, n, a, lda, w, work, lwork, rwork, info);
}

FBR_EXPORT void zheevd(const char *jobz, const char *uplo, int *n,
    double _Complex *a, int *lda, double *w,
    double _Complex *work, int *lwork,
    double *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    zheevd_(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}

