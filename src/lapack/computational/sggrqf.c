#include <blas_reference.h>
#include <math.h>

/*
 * SGGRQF - Compute a generalized RQ factorization of an M-by-N matrix A
 * and a P-by-N matrix B (real version of CGGRQF).
 */
extern void sgerqf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void sormrq_(char *side, char *trans, int *m, int *n, int *k,
                    float *a, int *lda, float *tau,
                    float *c, int *ldc, float *work, int *lwork, int *info);
extern void sgeqrf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sggrqf_(int *m, int *p, int *n,
                                       float *a, int *lda, float *taua,
                                       float *b, int *ldb, float *taub,
                                       float *work, int *lwork, int *info) {
    *info = 0;
    const int mv = *m;
    const int pv = *p;
    const int nv = *n;

    if (*lwork == -1) {
        int lw1 = -1, lw2 = -1, lw3 = -1;
        int dummy = 0;
        float qsize;
        sgerqf_(&mv, &nv, a, lda, taua, &qsize, &lw1, &dummy);
        lw1 = (int)qsize;
        sormrq_("R", "T", &pv, &nv, &mv, a, lda, taua, b, ldb, &qsize, &lw2, &dummy);
        lw2 = (int)qsize;
        sgeqrf_(&pv, &nv, b, ldb, taub, &qsize, &lw3, &dummy);
        lw3 = (int)qsize;
        int lw_max = lw1 > lw2 ? lw1 : lw2;
        if (lw3 > lw_max) lw_max = lw3;
        work[0] = (float)lw_max;
        return;
    }

    sgerqf_(&mv, &nv, a, lda, taua, work, lwork, info);
    if (*info != 0) return;

    sormrq_("R", "T", &pv, &nv, &mv, a, lda, taua, b, ldb, work, lwork, info);
    if (*info != 0) return;

    sgeqrf_(&pv, &nv, b, ldb, taub, work, lwork, info);
}
