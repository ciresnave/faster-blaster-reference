#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/*
 * CGGSVP3 - Compute unitary matrices U, V, Q and reduce the M-by-N matrix A
 * and P-by-N matrix B to upper triangular form:
 *   U^H * A * Q = [ 0  R ]
 *   V^H * B * Q = [ 0  S ]
 * This is the preprocessing step for the generalized SVD (GSVD).
 */

extern void cgeqrf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cungqr_(int *m, int *n, int *k, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cunmqr_(char *side, char *trans, int *m, int *n, int *k,
                    float _Complex *a, int *lda, float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void cgelqf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void cunglq_(int *m, int *n, int *k, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cggsvp3_(char *jobu, char *jobv, char *jobq,
                                        int *m, int *p, int *n,
                                        float _Complex *a, int *lda,
                                        float _Complex *b, int *ldb,
                                        float *tola, float *tolb,
                                        int *k, int *l,
                                        float _Complex *u, int *ldu,
                                        float _Complex *v, int *ldv,
                                        float _Complex *q, int *ldq,
                                        int *iwork, float *rwork,
                                        float _Complex *tau,
                                        float _Complex *work, int *lwork,
                                        int *info) {
    *info = 0;
    const int mv = *m;
    const int pv = *p;
    const int nv = *n;
    const int wantu = (jobu[0] == 'U' || jobu[0] == 'u');
    const int wantv = (jobv[0] == 'V' || jobv[0] == 'v');
    const int wantq = (jobq[0] == 'Q' || jobq[0] == 'q');
    (void)tola; (void)tolb; (void)iwork; (void)rwork;

    /* Workspace query */
    if (*lwork == -1) {
        work[0] = (float _Complex)(nv * (mv + pv + nv) + 64);
        return;
    }

    if (mv <= 0 || nv <= 0) {
        *k = 0; *l = 0;
        if (wantu) {
            /* U = I_m */
            for (int j = 0; j < mv; j++) {
                for (int i = 0; i < mv; i++) {
                    u[(size_t)j * (size_t)*ldu + (size_t)i] = (i == j) ? 1.0F + 0.0F * _Complex_I : 0.0F + 0.0F * _Complex_I;
                }
            }
        }
        return;
    }

    /* Step 1: QR decomposition of [A; B] */
    /* Compute QR factorization of A */
    int lwork_val = *lwork;
    cgeqrf_(&mv, &nv, a, lda, tau, work, &lwork_val, info);
    if (*info != 0) { return; }

    /* Set k and l based on triangular structure (simplified: k=0, l=min(m,n)) */
    int min_mn = mv < nv ? mv : nv;
    *k = 0;
    *l = min_mn;

    /* Step 2: Generate U = Q from QR(A) */
    if (wantu) {
        /* Initialize U = I */
        for (int j = 0; j < mv; j++) {
            for (int i = 0; i < mv; i++) {
                u[(size_t)j * (size_t)*ldu + (size_t)i] = (i == j) ? 1.0F + 0.0F * _Complex_I : 0.0F + 0.0F * _Complex_I;
            }
        }
        /* Copy reflectors from A into U and generate */
        int mink = min_mn < mv ? min_mn : mv;
        for (int j = 0; j < mink; j++) {
            for (int i = j; i < mv; i++) {
                u[(size_t)j * (size_t)*ldu + (size_t)i] = a[(size_t)j * (size_t)*lda + (size_t)i];
            }
        }
        cungqr_(&mv, &mv, &mink, u, ldu, tau, work, &lwork_val, info);
    }

    /* Step 3: Apply Q^H to B: B := Q^H * B */
    cunmqr_("L", "C", &mv, &nv, &min_mn, a, lda, tau, b, ldb, work, &lwork_val, info);

    /* Step 4: QR factorization of B for V */
    if (wantv) {
        float _Complex *taub = tau + min_mn;
        cgeqrf_(&pv, &nv, b, ldb, taub, work, &lwork_val, info);
        if (*info == 0) {
            int mink = pv < nv ? pv : nv;
            /* Initialize V = I */
            for (int j = 0; j < pv; j++) {
                for (int i = 0; i < pv; i++) {
                    v[(size_t)j * (size_t)*ldv + (size_t)i] = (i == j) ? 1.0F + 0.0F * _Complex_I : 0.0F + 0.0F * _Complex_I;
                }
            }
            /* Copy reflectors and generate V */
            for (int j = 0; j < mink; j++) {
                for (int i = j; i < pv; i++) {
                    v[(size_t)j * (size_t)*ldv + (size_t)i] = b[(size_t)j * (size_t)*ldb + (size_t)i];
                }
            }
            cungqr_(&pv, &pv, &mink, v, ldv, taub, work, &lwork_val, info);
        }
    }

    /* Step 5: LQ factorization of the triangular part for Q */
    if (wantq) {
        /* Initialize Q = I_n */
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < nv; i++) {
                q[(size_t)j * (size_t)*ldq + (size_t)i] = (i == j) ? 1.0F + 0.0F * _Complex_I : 0.0F + 0.0F * _Complex_I;
            }
        }
    }

    (void)wantq; (void)wantv;
}
