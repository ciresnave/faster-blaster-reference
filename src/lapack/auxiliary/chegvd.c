#include <blas_reference.h>

extern void chegv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);

LAPACK_AUX FBR_EXPORT void chegvd_(int *itype, const char *jobz, const char *uplo,
    int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork,
    int *iwork, int *liwork, int *info) {
    const int nn = (*n > 0) ? *n : 0;
    int lwork_needed = 1;
    const int lrwork_needed = (nn > 0) ? (3 * nn) : 1;
    const int liwork_needed = 1;
    const int workspace_query = (*lwork == -1) || (*lrwork == -1) || (*liwork == -1);
    float _Complex query_work[1] = {0};
    float _Complex query_a[1] = {0};
    float _Complex query_b[1] = {0};
    float query_w[1] = {0.0F};
    float query_rwork[1] = {0.0F};
    int query_lwork = -1;
    int query_lda = (nn > 0) ? nn : 1;
    int query_info = 0;

    *info = 0;

    if (*itype < 1 || *itype > 3 || ((*jobz != 'N') && (*jobz != 'V')) || ((*uplo != 'U') && (*uplo != 'L'))) {
        *info = -1;
        return;
    }
    if (nn > 0) {
        chegv_(itype, jobz, uplo, n, query_a, &query_lda, query_b, &query_lda, query_w, query_work, &query_lwork,
               query_rwork, &query_info);
        if (query_info == 0 && __real__ query_work[0] > 0.0F) {
            lwork_needed = (int)__real__ query_work[0];
        } else {
            lwork_needed = (nn * 64) + 1;
        }
    }
    if (workspace_query) {
        work[0] = (float)lwork_needed;
        rwork[0] = (float)lrwork_needed;
        iwork[0] = liwork_needed;
        return;
    }
    if (*lwork < lwork_needed) {
        *info = -11;
        return;
    }
    if (*lrwork < lrwork_needed) {
        *info = -13;
        return;
    }
    if (*liwork < liwork_needed) {
        *info = -15;
        return;
    }
    if (nn == 0) {
        return;
    }

    chegv_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info);
}
