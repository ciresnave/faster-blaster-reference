#include <blas_reference.h>

extern void cgeqrf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cunmqr_(char *side, char *trans, int *m, int *n, int *k,
                    float _Complex *a, int *lda, float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void cgerqf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cggqrf_(int *n, int *m, int *p, float _Complex *a, int *lda, float _Complex *taua,
                                      float _Complex *b, int *ldb, float _Complex *taub, float _Complex *work,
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
        float _Complex query_work = 0.0F + (0.0F * _Complex_I);
        cgeqrf_((int *)&nv, (int *)&mv, a, (int *)&ldav, taua, &query_work, &query_lwork, &dummy_info);
        if ((int)crealf(query_work) > query_max) {
            query_max = (int)crealf(query_work);
        }
    }
    if (nv > 0 && pv > 0 && kq > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        float _Complex query_work = 0.0F + (0.0F * _Complex_I);
        char side = 'L';
        char trans = 'C';
        cunmqr_(&side, &trans, (int *)&nv, (int *)&pv, (int *)&kq, a, (int *)&ldav, taua, b, (int *)&ldbv, &query_work,
                &query_lwork, &dummy_info);
        if ((int)crealf(query_work) > query_max) {
            query_max = (int)crealf(query_work);
        }
    }
    if (nv > 0 && pv > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        float _Complex query_work = 0.0F + (0.0F * _Complex_I);
        cgerqf_((int *)&nv, (int *)&pv, b, (int *)&ldbv, taub, &query_work, &query_lwork, &dummy_info);
        if ((int)crealf(query_work) > query_max) {
            query_max = (int)crealf(query_work);
        }
    }

    if (*lwork == -1) {
        work[0] = (float)query_max + (0.0F * _Complex_I);
        return;
    }
    if (*lwork < query_max) {
        *info = -11;
        return;
    }
    if (nv == 0 || (mv == 0 && pv == 0)) {
        work[0] = 1.0F + (0.0F * _Complex_I);
        return;
    }

    if (mv > 0) {
        cgeqrf_((int *)&nv, (int *)&mv, a, (int *)&ldav, taua, work, lwork, info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0 && kq > 0) {
        char side = 'L';
        char trans = 'C';
        cunmqr_(&side, &trans, (int *)&nv, (int *)&pv, (int *)&kq, a, (int *)&ldav, taua, b, (int *)&ldbv, work, lwork,
                info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0) {
        cgerqf_((int *)&nv, (int *)&pv, b, (int *)&ldbv, taub, work, lwork, info);
    }
}
