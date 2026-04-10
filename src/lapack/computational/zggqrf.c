#include <blas_reference.h>

extern void zgeqrf_(int *, int *, double _Complex *, int *, double _Complex *, double _Complex *, int *, int *);
extern void zunmqr_(char *, char *, int *, int *, int *,
                    double _Complex *, int *, double _Complex *,
                    double _Complex *, int *, double _Complex *, int *, int *);
extern void zgerqf_(int *, int *, double _Complex *, int *,
                    double _Complex *, double _Complex *, int *, int *);

LAPACK_KERNEL FBR_EXPORT void zggqrf_(int *n, int *m, int *p, double _Complex *a, int *lda, double _Complex *taua,
                                      double _Complex *b, int *ldb, double _Complex *taub, double _Complex *work,
                                      int *lwork, int *info) {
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
        double _Complex query_work = 0.0 + (0.0 * _Complex_I);
        zgeqrf_((int *)&nv, (int *)&mv, a, (int *)&ldav, taua, &query_work, &query_lwork, &dummy_info);
        if ((int)creal(query_work) > query_max) {
            query_max = (int)creal(query_work);
        }
    }
    if (nv > 0 && pv > 0 && kq > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        double _Complex query_work = 0.0 + (0.0 * _Complex_I);
        char side = 'L';
        char trans = 'C';
        zunmqr_(&side, &trans, (int *)&nv, (int *)&pv, (int *)&kq, a, (int *)&ldav, taua, b, (int *)&ldbv, &query_work,
                &query_lwork, &dummy_info);
        if ((int)creal(query_work) > query_max) {
            query_max = (int)creal(query_work);
        }
    }
    if (nv > 0 && pv > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        double _Complex query_work = 0.0 + (0.0 * _Complex_I);
        zgerqf_((int *)&nv, (int *)&pv, b, (int *)&ldbv, taub, &query_work, &query_lwork, &dummy_info);
        if ((int)creal(query_work) > query_max) {
            query_max = (int)creal(query_work);
        }
    }

    if (*lwork == -1) {
        work[0] = (double)query_max + (0.0 * _Complex_I);
        return;
    }
    if (*lwork < query_max) {
        *info = -11;
        return;
    }
    if (nv == 0 || (mv == 0 && pv == 0)) {
        work[0] = 1.0 + (0.0 * _Complex_I);
        return;
    }

    if (mv > 0) {
        zgeqrf_((int *)&nv, (int *)&mv, a, (int *)&ldav, taua, work, lwork, info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0 && kq > 0) {
        char side = 'L';
        char trans = 'C';
        zunmqr_(&side, &trans, (int *)&nv, (int *)&pv, (int *)&kq, a, (int *)&ldav, taua, b, (int *)&ldbv, work, lwork,
                info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0) {
        zgerqf_((int *)&nv, (int *)&pv, b, (int *)&ldbv, taub, work, lwork, info);
    }
}
