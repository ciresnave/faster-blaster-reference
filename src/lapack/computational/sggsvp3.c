#include <blas_reference.h>

extern void sggsvp_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n,
                    float *a, const int *lda, float *b, const int *ldb, const float *tola, const float *tolb,
                    int *k, int *l, float *u, const int *ldu, float *v, const int *ldv, float *q, const int *ldq,
                    int *iwork, float *tau, float *work, int *info);

LAPACK_KERNEL FBR_EXPORT void sggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, float *a, int *lda,
                                       float *b, int *ldb, float *tola, float *tolb, int *k, int *l, float *u,
                                       int *ldu, float *v, int *ldv, float *q, int *ldq, int *iwork, float *tau,
                                       float *work, int *lwork, int *info) {
    int recommended_lwork = 1;

    if (info == NULL) {
        return;
    }

    *info = 0;
    if (m != NULL && p != NULL && n != NULL) {
        int mv = (*m > 0) ? *m : 0;
        int pv = (*p > 0) ? *p : 0;
        int nv = (*n > 0) ? *n : 0;

        recommended_lwork = (nv > 0) ? ((nv * (mv + pv + nv)) + 64) : 1;
    }

    if (lwork == NULL) {
        *info = -24;
        return;
    }

    if (*lwork == -1) {
        if (work != NULL) {
            work[0] = (float)recommended_lwork;
        }
        return;
    }

    if (*lwork < recommended_lwork) {
        *info = -24;
        return;
    }

    sggsvp_(jobu, jobv, jobq, m, p, n, a, lda, b, ldb, tola, tolb, k, l, u, ldu, v, ldv, q, ldq, iwork, tau, work,
            info);

    if (work != NULL && *info == 0) {
        work[0] = (float)recommended_lwork;
    }
}