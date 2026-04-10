#include <blas_reference.h>

extern void chegv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);

LAPACK_AUX FBR_EXPORT void chegvd_(int *itype, const char *jobz, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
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

    chegv_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info);
}
