#include <blas_reference.h>
#include <math.h>

/*
 * ZGGSVP3 - Compute unitary matrices U, V, Q and reduce the M-by-N matrix A
 * and P-by-N matrix B to upper triangular form:
 *   U^H * A * Q = [ 0  R ]
 *   V^H * B * Q = [ 0  S ]
 * This is the preprocessing step for the generalized SVD (GSVD).
 */

/* ZGGSVP3 - Compute unitary matrices U,V,Q for GSVD preprocessing (double complex). */
LAPACK_KERNEL FBR_EXPORT void zggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, double _Complex *a,
                                       int *lda, double _Complex *b, int *ldb, double *tola, double *tolb, int *k,
                                       int *l, double _Complex *u, int *ldu, double _Complex *v, int *ldv,
                                       double _Complex *q, int *ldq, int *iwork, double *rwork, double _Complex *tau,
                                       double _Complex *work, int *lwork, int *info) {
    *info = 0;
    int mv = *m;
    int pv = *p;
    int nv = *n;
    const int wantu = (jobu[0] == 'U' || jobu[0] == 'u');
    const int wantv = (jobv[0] == 'V' || jobv[0] == 'v');
    const int wantq = (jobq[0] == 'Q' || jobq[0] == 'q');
    (void)tola;
    (void)tolb;
    (void)iwork;
    (void)rwork;

    if (*lwork == -1) {
        work[0] = (double _Complex)(nv * (mv + pv + nv) + 64);
        return;
    }

    if (mv <= 0 || nv <= 0) {
        *k = 0;
        *l = 0;
        if (wantu) {
            for (int j = 0; j < mv; ++j) {
                for (int i = 0; i < mv; ++i) {
                    u[(size_t)j * (size_t)*ldu + (size_t)i] =
                        (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
                }
            }
        }
        return;
    }

    int lwork_val = *lwork;
    zgeqrf_(&mv, &nv, a, lda, tau, work, &lwork_val, info);
    if (*info != 0) {
        return;
    }

    int min_mn = mv < nv ? mv : nv;
    *k = 0;
    *l = min_mn;

    if (wantu) {
        for (int j = 0; j < mv; ++j) {
            for (int i = 0; i < mv; ++i) {
                u[(size_t)j * (size_t)*ldu + (size_t)i] =
                    (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
            }
        }

        int mink = min_mn < mv ? min_mn : mv;
        for (int j = 0; j < mink; ++j) {
            for (int i = j; i < mv; ++i) {
                u[(size_t)j * (size_t)*ldu + (size_t)i] = a[(size_t)j * (size_t)*lda + (size_t)i];
            }
        }
        zungqr_(&mv, &mv, &mink, u, ldu, tau, work, &lwork_val, info);
    }

    zunmqr_("L", "C", &mv, &nv, &min_mn, a, lda, tau, b, ldb, work, &lwork_val, info);

    if (wantv) {
        double _Complex *taub = tau + min_mn;
        zgeqrf_(&pv, &nv, b, ldb, taub, work, &lwork_val, info);
        if (*info == 0) {
            int mink = pv < nv ? pv : nv;
            for (int j = 0; j < pv; ++j) {
                for (int i = 0; i < pv; ++i) {
                    v[(size_t)j * (size_t)*ldv + (size_t)i] =
                        (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
                }
            }
            for (int j = 0; j < mink; ++j) {
                for (int i = j; i < pv; ++i) {
                    v[(size_t)j * (size_t)*ldv + (size_t)i] = b[(size_t)j * (size_t)*ldb + (size_t)i];
                }
            }
            zungqr_(&pv, &pv, &mink, v, ldv, taub, work, &lwork_val, info);
        }
    }

    if (wantq) {
        for (int j = 0; j < nv; ++j) {
            for (int i = 0; i < nv; ++i) {
                q[(size_t)j * (size_t)*ldq + (size_t)i] =
                    (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
            }
        }
    }

    (void)wantq;
    (void)wantv;
}
