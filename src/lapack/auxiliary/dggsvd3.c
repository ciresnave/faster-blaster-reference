#include <blas_reference.h>

extern void dggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double *a, int *lda,
                    double *b, int *ldb, double *alpha, double *beta, double *u, int *ldu, double *v, int *ldv,
                    double *q, int *ldq, double *work, int *iwork, int *info);

FBR_EXPORT void dggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double *a,
                         int *lda, double *b, int *ldb, double *alpha, double *beta, double *u, int *ldu,
                         double *v, int *ldv, double *q, int *ldq, double *work, int *lwork, int *iwork,
                         int *info) {
    int recommended_lwork = 1;

    if (info == NULL) {
        return;
    }

    *info = 0;
    if (n != NULL && *n > 0) {
        recommended_lwork = 3 * (*n);
    }

    if (lwork == NULL) {
        *info = -22;
        return;
    }

    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = (double)recommended_lwork;
        }
        return;
    }

    if (*lwork < recommended_lwork) {
        *info = -22;
        return;
    }

    dggsvd_(jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, iwork, info);

    if (work != NULL && *info == 0) {
        work[0] = (double)recommended_lwork;
    }
}