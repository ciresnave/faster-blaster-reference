#include <blas_reference.h>

extern void sgerqf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void sormrq_(char *side, char *trans, int *m, int *n, int *k,
                    float *a, int *lda, float *tau,
                    float *c, int *ldc, float *work, int *lwork, int *info);
extern void sgeqrf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sggrqf_(int *m, int *p, int *n, float *a, int *lda, float *taua, float *b, int *ldb,
                                      float *taub, float *work, int *lwork, int *info) {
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
        float query_work = 0.0F;
        sgerqf_((int *)&mv, (int *)&nv, a, (int *)&ldav, taua, &query_work, &query_lwork, &dummy_info);
        if ((int)query_work > query_max) {
            query_max = (int)query_work;
        }
    }
    if (pv > 0 && nv > 0 && kr > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        float query_work = 0.0F;
        char side = 'R';
        char trans = 'T';
        sormrq_(&side, &trans, (int *)&pv, (int *)&nv, (int *)&kr, a, (int *)&ldav, taua, b, (int *)&ldbv, &query_work,
                &query_lwork, &dummy_info);
        if ((int)query_work > query_max) {
            query_max = (int)query_work;
        }
    }
    if (pv > 0 && nv > 0) {
        int query_lwork = -1;
        int dummy_info = 0;
        float query_work = 0.0F;
        sgeqrf_((int *)&pv, (int *)&nv, b, (int *)&ldbv, taub, &query_work, &query_lwork, &dummy_info);
        if ((int)query_work > query_max) {
            query_max = (int)query_work;
        }
    }

    if (*lwork == -1) {
        work[0] = (float)query_max;
        return;
    }
    if (*lwork < query_max) {
        *info = -11;
        return;
    }
    if (nv == 0 || (mv == 0 && pv == 0)) {
        work[0] = 1.0F;
        return;
    }

    if (mv > 0) {
        sgerqf_((int *)&mv, (int *)&nv, a, (int *)&ldav, taua, work, lwork, info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0 && kr > 0) {
        char side = 'R';
        char trans = 'T';
        sormrq_(&side, &trans, (int *)&pv, (int *)&nv, (int *)&kr, a, (int *)&ldav, taua, b, (int *)&ldbv, work, lwork,
                info);
        if (*info != 0) {
            return;
        }
    }
    if (pv > 0) {
        sgeqrf_((int *)&pv, (int *)&nv, b, (int *)&ldbv, taub, work, lwork, info);
    }
}
