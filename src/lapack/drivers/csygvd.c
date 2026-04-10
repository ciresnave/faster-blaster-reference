#include <stdint.h>

#include <blas_reference.h>

extern void csygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);

LAPACK_AUX FBR_EXPORT void csygvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda,
                                   float _Complex *b, int *ldb, float *w, float _Complex *work, int *lwork,
                                   float *rwork, int *lrwork, int *iwork, int *liwork, int *info) {
    const int nn = (n != NULL) ? *n : 0;
    const int required_lwork = (nn > 1) ? (nn * nn + (2 * nn)) : 1;
    const int required_lrwork = (nn > 1) ? (2 * nn) : 1;
    const int required_liwork = (nn > 0) ? nn : 1;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if ((lwork != NULL && *lwork == -1) || (lrwork != NULL && *lrwork == -1) || (liwork != NULL && *liwork == -1)) {
        if (work != NULL) {
            work[0] = (float _Complex)required_lwork;
        }
        if (rwork != NULL) {
            rwork[0] = (float)required_lrwork;
        }
        if (iwork != NULL) {
            iwork[0] = required_liwork;
        }
        return;
    }

    if (work == NULL) {
        *info = -10;
        return;
    }
    if (lwork == NULL || *lwork < required_lwork) {
        *info = -11;
        return;
    }
    if (rwork == NULL) {
        *info = -12;
        return;
    }
    if (lrwork == NULL || *lrwork < required_lrwork) {
        *info = -13;
        return;
    }
    if (iwork == NULL) {
        *info = -14;
        return;
    }
    if (liwork == NULL || *liwork < required_liwork) {
        *info = -15;
        return;
    }

    csygv_(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, rwork, info);
    if (*info == 0 && nn > 0) {
        iwork[0] = nn;
    }
}

