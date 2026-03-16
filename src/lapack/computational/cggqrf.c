#include <blas_reference.h>
#include <math.h>

/*
 * CGGQRF - Compute a generalized QR factorization of an N-by-M matrix A
 * and an N-by-P matrix B:
 *   A = Q * R,   B = Q * T * Z
 * where Q is N-by-N unitary, R is M-by-M upper triangular,
 * T is N-by-P upper triangular, and Z is P-by-P unitary.
 */

extern void cgeqrf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cunmqr_(char *side, char *trans, int *m, int *n, int *k,
                    float _Complex *a, int *lda, float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void cgerqf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cggqrf_(int *n, int *m, int *p,
                                       float _Complex *a, int *lda, float _Complex *taua,
                                       float _Complex *b, int *ldb, float _Complex *taub,
                                       float _Complex *work, int *lwork, int *info) {
    *info = 0;
    const int nv = *n;
    const int mv = *m;
    const int pv = *p;
    const int ka = nv < mv ? nv : mv;  /* min(n,m) */
    const int kb = nv < pv ? nv : pv;  /* min(n,p) */
    (void)kb;

    /* Workspace query */
    if (*lwork == -1) {
        int lw1 = -1, lw2 = -1, lw3 = -1;
        int dummy = 0;
        float _Complex qsize;
        cgeqrf_(&nv, &mv, a, lda, taua, &qsize, &lw1, &dummy);
        lw1 = (int)crealf(qsize);
        cunmqr_("L", "C", &nv, &pv, &ka, a, lda, taua, b, ldb, &qsize, &lw2, &dummy);
        lw2 = (int)crealf(qsize);
        cgerqf_(&nv, &pv, b, ldb, taub, &qsize, &lw3, &dummy);
        lw3 = (int)crealf(qsize);
        int lw_max = lw1 > lw2 ? lw1 : lw2;
        if (lw3 > lw_max) { lw_max = lw3; }
        work[0] = (float _Complex)lw_max;
        return;
    }

    /* Step 1: QR factorization of A: A = Q * R */
    cgeqrf_(&nv, &mv, a, lda, taua, work, lwork, info);
    if (*info != 0) { return; }

    /* Step 2: Apply Q^H to B from the left: B := Q^H * B */
    cunmqr_("L", "C", &nv, &pv, &ka, a, lda, taua, b, ldb, work, lwork, info);
    if (*info != 0) { return; }

    /* Step 3: RQ factorization of (Q^H * B): T * Z decomposition */
    cgerqf_(&nv, &pv, b, ldb, taub, work, lwork, info);
}
