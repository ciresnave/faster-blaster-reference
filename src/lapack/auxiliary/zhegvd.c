#include <blas_reference.h>

extern void zhegv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                   double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                   int *info);

LAPACK_AUX FBR_EXPORT void zhegvd_(int *itype, const char *jobz, const char *uplo,
    int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double *w, double _Complex *work, int *lwork, double *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    (void)lrwork;
    (void)iwork;
    (void)liwork;

    *info = 0;

    if (*itype < 1 || *itype > 3 || ((*jobz != 'N') && (*jobz != 'V')) || ((*uplo != 'U') && (*uplo != 'L'))) {
        *info = -1;
        return;
    }
    if (*lwork < (2 * (*n > 0 ? *n : 1))) {
        *info = -9;
        return;
    }

    zhegv_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info);
}
