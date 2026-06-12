/* CPOEVD - compatibility alias to CHEEVD. */
#include <blas_reference.h>

extern void cheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cpoevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                                      float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork,
                                      int *liwork, int *info) {
    cheevd_(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}
