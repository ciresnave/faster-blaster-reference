#include <blas_reference.h>

extern void dggsvp_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n,
                    double *a, const int *lda, double *b, const int *ldb, const double *tola, const double *tolb,
                    int *k, int *l, double *u, const int *ldu, double *v, const int *ldv, double *q,
                    const int *ldq, int *iwork, double *tau, double *work, int *info);

LAPACK_KERNEL FBR_EXPORT void dggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, double *a,
                                       int *lda, double *b, int *ldb, double *tola, double *tolb, int *k, int *l,
                                       double *u, int *ldu, double *v, int *ldv, double *q, int *ldq, int *iwork,
                                       double *tau, double *work, int *lwork, int *info) {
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
            work[0] = (double)recommended_lwork;
        }
        return;
    }

    if (*lwork < recommended_lwork) {
        *info = -24;
        return;
    }

    dggsvp_(jobu, jobv, jobq, m, p, n, a, lda, b, ldb, tola, tolb, k, l, u, ldu, v, ldv, q, ldq, iwork, tau, work,
            info);

    if (work != NULL && *info == 0) {
        work[0] = (double)recommended_lwork;
    }
}