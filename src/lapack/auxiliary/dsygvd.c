#include <blas_reference.h>

extern int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w,
                     double *work, int lwork, int *info);

LAPACK_AUX FBR_EXPORT void dsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda,
                                   double *b, int *ldb, double *w, double *work, int *lwork, int *iwork, int *liwork,
                                   int *info) {
    const int nn = (*n > 0) ? *n : 0;
    const int lwork_needed = (nn > 0) ? (3 * nn) : 1;
    const int liwork_needed = 1;
    const int workspace_query = (*lwork == -1) || (*liwork == -1);

    *info = 0;

    if (*itype < 1 || *itype > 3 || ((*jobz != 'N') && (*jobz != 'V')) || ((*uplo != 'U') && (*uplo != 'L'))) {
        *info = -1;
        return;
    }
    if (workspace_query) {
        work[0] = (double)lwork_needed;
        iwork[0] = liwork_needed;
        return;
    }
    if (*lwork < lwork_needed) {
        *info = -11;
        return;
    }
    if (*liwork < liwork_needed) {
        *info = -13;
        return;
    }
    if (nn == 0) {
        return;
    }

    *info = dsygv_ref(*itype, *jobz, *uplo, *n, a, *lda, b, *ldb, w, work, *lwork, info);
}
