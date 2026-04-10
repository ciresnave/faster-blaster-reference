#include <blas_reference.h>

extern void zgerqf_(int *, int *, double _Complex *, int *,
                    double _Complex *, double _Complex *, int *, int *);
extern void zunmrq_(char *, char *, int *, int *, int *,
                    double _Complex *, int *, double _Complex *,
                    double _Complex *, int *, double _Complex *, int *, int *);
extern void zgeqrf_(int *, int *, double _Complex *, int *, double _Complex *, double _Complex *, int *, int *);

LAPACK_KERNEL FBR_EXPORT void zggrqf_(int *m, int *p, int *n, double _Complex *a, int *lda, double _Complex *taua,
                                      double _Complex *b, int *ldb, double _Complex *taub, double _Complex *work,
                                      int *lwork, int *info) {
    const int mv = *m;
    const int pv = *p;
    const int nv = *n;
    const int ldav = *lda;
    const int ldbv = *ldb;
    const int kr = (mv < nv) ? mv : nv;
    int query_max = 1;

    *info = 0;
    if (mv < 0) {
        *info = -1;
        return;
    }
    if (pv < 0) {
        *info = -2;
        return;
    }
    if (nv < 0) {
        *info = -3;
        return;
    }
    if (ldav < ((mv > 1) ? mv : 1)) {
        *info = -5;
        return;
    }
    if (ldbv < ((pv > 1) ? pv : 1)) {
        *info = -8;
        return;
    }

    if (mv > 0 && nv > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        double _Complex query_work = 0.0 + (0.0 * _Complex_I);
        zgerqf_((int *)&mv, (int *)&nv, a, (int *)&ldav, taua, &query_work, &query_lwork, &dummy_info);
        if ((int)creal(query_work) > query_max) {
            query_max = (int)creal(query_work);
        }
    }
    if (pv > 0 && nv > 0 && kr > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        double _Complex query_work = 0.0 + (0.0 * _Complex_I);
        char side = 'R';
        char trans = 'C';
        zunmrq_(&side, &trans, (int *)&pv, (int *)&nv, (int *)&kr, a, (int *)&ldav, taua, b, (int *)&ldbv, &query_work,
                &query_lwork, &dummy_info);
        if ((int)creal(query_work) > query_max) {
            query_max = (int)creal(query_work);
        }
    }
    if (pv > 0 && nv > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        double _Complex query_work = 0.0 + (0.0 * _Complex_I);
        zgeqrf_((int *)&pv, (int *)&nv, b, (int *)&ldbv, taub, &query_work, &query_lwork, &dummy_info);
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
        zgerqf_((int *)&mv, (int *)&nv, a, (int *)&ldav, taua, work, lwork, info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0 && kr > 0) {
        char side = 'R';
        char trans = 'C';
        zunmrq_(&side, &trans, (int *)&pv, (int *)&nv, (int *)&kr, a, (int *)&ldav, taua, b, (int *)&ldbv, work, lwork,
                info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0) {
        zgeqrf_((int *)&pv, (int *)&nv, b, (int *)&ldbv, taub, work, lwork, info);
    }
}
