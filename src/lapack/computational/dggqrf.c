/* Generalized QR factorization. */
#include <blas_reference.h>

extern void dgeqrf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
extern void dormqr_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau, double *c,
                    int *ldc, double *work, int *lwork, int *info);
extern void dgerqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void dggqrf_(int *n, int *m, int *p, double *a, int *lda, double *taua, double *b, int *ldb,
                                      double *taub, double *work, int *lwork, int *info) {
    const int nv = *n;
    const int mv = *m;
    const int pv = *p;
    const int ldav = *lda;
    const int ldbv = *ldb;
    const int kq = (nv < mv) ? nv : mv;
    int query_max = 1;

    *info = 0;
    if (nv < 0) {
        *info = -1;
        return;
    }
    if (mv < 0) {
        *info = -2;
        return;
    }
    if (pv < 0) {
        *info = -3;
        return;
    }
    if (ldav < ((nv > 1) ? nv : 1)) {
        *info = -5;
        return;
    }
    if (ldbv < ((nv > 1) ? nv : 1)) {
        *info = -8;
        return;
    }

    if (nv > 0 && mv > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        double query_work = 0.0;
        dgeqrf_((int *)&nv, (int *)&mv, a, (int *)&ldav, taua, &query_work, &query_lwork, &dummy_info);
        if ((int)query_work > query_max) {
            query_max = (int)query_work;
        }
    }
    if (nv > 0 && pv > 0 && kq > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        double query_work = 0.0;
        char side = 'L';
        char trans = 'T';
        dormqr_(&side, &trans, (int *)&nv, (int *)&pv, (int *)&kq, a, (int *)&ldav, taua, b, (int *)&ldbv, &query_work,
                &query_lwork, &dummy_info);
        if ((int)query_work > query_max) {
            query_max = (int)query_work;
        }
    }
    if (nv > 0 && pv > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        double query_work = 0.0;
        dgerqf_((int *)&nv, (int *)&pv, b, (int *)&ldbv, taub, &query_work, &query_lwork, &dummy_info);
        if ((int)query_work > query_max) {
            query_max = (int)query_work;
        }
    }

    if (*lwork == -1) {
        work[0] = (double)query_max;
        return;
    }
    if (*lwork < query_max) {
        *info = -11;
        return;
    }
    if (nv == 0 || (mv == 0 && pv == 0)) {
        work[0] = 1.0;
        return;
    }

    if (mv > 0) {
        dgeqrf_((int *)&nv, (int *)&mv, a, (int *)&ldav, taua, work, lwork, info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0 && kq > 0) {
        char side = 'L';
        char trans = 'T';
        dormqr_(&side, &trans, (int *)&nv, (int *)&pv, (int *)&kq, a, (int *)&ldav, taua, b, (int *)&ldbv, work, lwork,
                info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0) {
        dgerqf_((int *)&nv, (int *)&pv, b, (int *)&ldbv, taub, work, lwork, info);
    }
}
