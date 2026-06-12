#include <blas_reference.h>

extern void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda,
                    float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv,
                    float *q, int *ldq, float *work, int *iwork, int *info);

FBR_EXPORT void sggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a,
                         int *lda, float *b, int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v,
                         int *ldv, float *q, int *ldq, float *work, int *lwork, int *iwork, int *info) {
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
            work[0] = (float)recommended_lwork;
        }
        return;
    }

    if (*lwork < recommended_lwork) {
        *info = -22;
        return;
    }

    sggsvd_(jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, iwork, info);

    if (work != NULL && *info == 0) {
        work[0] = (float)recommended_lwork;
    }
}