#include <blas_reference.h>

extern void cgerqf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cunmrq_(char *side, char *trans, int *m, int *n, int *k,
                    float _Complex *a, int *lda, float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void cgeqrf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cggrqf_(int *m, int *p, int *n, float _Complex *a, int *lda, float _Complex *taua,
                                      float _Complex *b, int *ldb, float _Complex *taub, float _Complex *work,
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
        float _Complex query_work = 0.0F + (0.0F * _Complex_I);
        cgerqf_((int *)&mv, (int *)&nv, a, (int *)&ldav, taua, &query_work, &query_lwork, &dummy_info);
        if ((int)crealf(query_work) > query_max) {
            query_max = (int)crealf(query_work);
        }
    }
    if (pv > 0 && nv > 0 && kr > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        float _Complex query_work = 0.0F + (0.0F * _Complex_I);
        char side = 'R';
        char trans = 'C';
        cunmrq_(&side, &trans, (int *)&pv, (int *)&nv, (int *)&kr, a, (int *)&ldav, taua, b, (int *)&ldbv, &query_work,
                &query_lwork, &dummy_info);
        if ((int)crealf(query_work) > query_max) {
            query_max = (int)crealf(query_work);
        }
    }
    if (pv > 0 && nv > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        float _Complex query_work = 0.0F + (0.0F * _Complex_I);
        cgeqrf_((int *)&pv, (int *)&nv, b, (int *)&ldbv, taub, &query_work, &query_lwork, &dummy_info);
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
        cgerqf_((int *)&mv, (int *)&nv, a, (int *)&ldav, taua, work, lwork, info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0 && kr > 0) {
        char side = 'R';
        char trans = 'C';
        cunmrq_(&side, &trans, (int *)&pv, (int *)&nv, (int *)&kr, a, (int *)&ldav, taua, b, (int *)&ldbv, work, lwork,
                info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0) {
        cgeqrf_((int *)&pv, (int *)&nv, b, (int *)&ldbv, taub, work, lwork, info);
    }
}
