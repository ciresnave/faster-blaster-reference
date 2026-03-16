#include <blas_reference.h>
#include <math.h>

/*
 * CGGRQF - Compute a generalized RQ factorization of an M-by-N matrix A
 * and a P-by-N matrix B:
 *   A = R * Q,   B = Z * T * Q
 * where Q is N-by-N unitary, R is M-by-M upper triangular,
 * T is P-by-P upper triangular, and Z is P-by-P unitary.
 */

extern void cgerqf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cunmrq_(char *side, char *trans, int *m, int *n, int *k,
                    float _Complex *a, int *lda, float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void cgeqrf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cggrqf_(int *m, int *p, int *n,
                                       float _Complex *a, int *lda, float _Complex *taua,
                                       float _Complex *b, int *ldb, float _Complex *taub,
                                       float _Complex *work, int *lwork, int *info) {
    *info = 0;
    const int mv = *m;
    const int pv = *p;
    const int nv = *n;
    const int ka = mv < nv ? mv : nv;  /* min(m,n) */
    (void)ka;

    /* Workspace query */
    if (*lwork == -1) {
        int lw1 = -1, lw2 = -1, lw3 = -1;
        int dummy = 0;
        float _Complex qsize;
        cgerqf_(&mv, &nv, a, lda, taua, &qsize, &lw1, &dummy);
        lw1 = (int)crealf(qsize);
        cunmrq_("R", "C", &pv, &nv, &mv, a, lda, taua, b, ldb, &qsize, &lw2, &dummy);
        lw2 = (int)crealf(qsize);
        cgeqrf_(&pv, &nv, b, ldb, taub, &qsize, &lw3, &dummy);
        lw3 = (int)crealf(qsize);
        int lw_max = lw1 > lw2 ? lw1 : lw2;
        if (lw3 > lw_max) { lw_max = lw3; }
        work[0] = (float _Complex)lw_max;
        return;
    }

    /* Step 1: RQ factorization of A: A = R * Q */
    cgerqf_(&mv, &nv, a, lda, taua, work, lwork, info);
    if (*info != 0) { return; }

    /* Step 2: Apply Q^H to B from the right: B := B * Q^H */
    cunmrq_("R", "C", &pv, &nv, &mv, a, lda, taua, b, ldb, work, lwork, info);
    if (*info != 0) { return; }

    /* Step 3: QR factorization of (B * Q^H): Z * T decomposition */
    cgeqrf_(&pv, &nv, b, ldb, taub, work, lwork, info);
}
