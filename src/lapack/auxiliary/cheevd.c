#include <blas_reference.h>
#include <math.h>

/* CHEEVD - Complex Hermitian eigenvalue via divide-and-conquer.
   Reference impl: delegates to CHEEV (QR iteration, always correct). */
extern void cheev_(const char *jobz, const char *uplo, int *n,
    float _Complex *a, int *lda, float *w,
    float _Complex *work, int *lwork, float *rwork, int *info);

LAPACK_AUX FBR_EXPORT void cheevd_(const char *jobz, const char *uplo, int *n,
    float _Complex *a, int *lda, float *w,
    float _Complex *work, int *lwork,
    float *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    /* Reference: D&C algorithm not implemented; use QR iteration via CHEEV */
    (void)lrwork; (void)iwork; (void)liwork;
    cheev_(jobz, uplo, n, a, lda, w, work, lwork, rwork, info);
}

FBR_EXPORT void cheevd(const char *jobz, const char *uplo, int *n,
    float _Complex *a, int *lda, float *w,
    float _Complex *work, int *lwork,
    float *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    cheevd_(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}

