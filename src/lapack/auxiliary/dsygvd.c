#include <blas_reference.h>

extern int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w,
                     double *work, int lwork, int *info);

LAPACK_AUX FBR_EXPORT void dsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda,
                                   double *b, int *ldb, double *w, double *work, int *lwork, int *iwork, int *liwork,
                                   int *info) {
    (void)iwork;
    (void)liwork;

    *info = 0;

    if (*itype < 1 || *itype > 3 || ((*jobz != 'N') && (*jobz != 'V')) || ((*uplo != 'U') && (*uplo != 'L'))) {
        *info = -1;
        return;
    }
    if (*lwork < (3 * (*n > 0 ? *n : 1))) {
        *info = -9;
        return;
    }

    *info = dsygv_ref(*itype, *jobz, *uplo, *n, a, *lda, b, *ldb, w, work, *lwork, info);
}
