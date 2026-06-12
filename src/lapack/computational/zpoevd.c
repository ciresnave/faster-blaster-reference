/* ZPOEVD - compatibility alias to ZHEEVD. */
#include <blas_reference.h>

extern void zheevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                    double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);

LAPACK_KERNEL FBR_EXPORT void zpoevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                                      double *w, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                                      int *iwork, int *liwork, int *info) {
    zheevd_(jobz, uplo, n, a, lda, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}
