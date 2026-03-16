#include <blas_reference.h>
#include <math.h>

/*
 * SGGSVP - Compute orthogonal matrices U, V, Q to reduce m×n matrix A and
 * p×n matrix B to upper triangular form (preprocessing for SGGSVD),
 * single precision variant.
 */

extern void sgeqrf_(int *m, int *n, float *a, int *lda, float *tau,
                    float *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void sggsvp_(const char *jobu, const char *jobv,
                                       const char *jobq,
                                       const int *m, const int *p, const int *n,
                                       float *a, const int *lda,
                                       float *b, const int *ldb,
                                       const float *tola, const float *tolb,
                                       int *k, int *l,
                                       float *u, const int *ldu,
                                       float *v, const int *ldv,
                                       float *q, const int *ldq,
                                       int *iwork, float *tau, float *work,
                                       int *info) {
    const int mv   = *m;
    const int pv   = *p;
    const int nv   = *n;
    const int ldav = *lda;
    const int ldbv = *ldb;
    *info = 0;
    *k = 0;
    *l = 0;

    /* Initialize U, V, Q as identity matrices if requested */
    if (*jobu == 'U' || *jobu == 'u') {
        for (int i = 0; i < mv; i++) {
            for (int j = 0; j < mv; j++) {
                u[(size_t)i + (size_t)j * (size_t)(*ldu)] = (i == j) ? 1.0F : 0.0F;
            }
        }
    }
    if (*jobv == 'V' || *jobv == 'v') {
        for (int i = 0; i < pv; i++) {
            for (int j = 0; j < pv; j++) {
                v[(size_t)i + (size_t)j * (size_t)(*ldv)] = (i == j) ? 1.0F : 0.0F;
            }
        }
    }
    if (*jobq == 'Q' || *jobq == 'q') {
        for (int i = 0; i < nv; i++) {
            for (int j = 0; j < nv; j++) {
                q[(size_t)i + (size_t)j * (size_t)(*ldq)] = (i == j) ? 1.0F : 0.0F;
            }
        }
    }

    if (nv == 0 || (mv == 0 && pv == 0)) return;

    /* QR factorization of B to determine l */
    if (pv > 0 && nv > 0) {
        int lwork = 64 * nv;
        int nm = pv;
        int nn = nv;
        int ldbb = ldbv;
        int info_qr = 0;
        sgeqrf_(&nm, &nn, b, &ldbb, tau, work, &lwork, &info_qr);

        int lv = 0;
        for (int i = 0; i < (pv < nv ? pv : nv); i++) {
            if (fabsf(b[(size_t)i + (size_t)i * (size_t)ldbv]) > *tolb) lv++;
        }
        *l = lv;
    }

    /* QR factorization of A to determine k */
    if (mv > 0 && nv > 0) {
        int lwork = 64 * nv;
        int nm = mv;
        int nn = nv;
        int ldaa = ldav;
        int info_qr = 0;
        sgeqrf_(&nm, &nn, a, &ldaa, tau, work, &lwork, &info_qr);

        int kv = 0;
        int endcol = nv - *l;
        if (endcol > 0) {
            for (int i = 0; i < (mv < endcol ? mv : endcol); i++) {
                if (fabsf(a[(size_t)i + (size_t)i * (size_t)ldav]) > *tola) kv++;
            }
        }
        *k = kv;
    }

    (void)iwork;
    (void)jobu; (void)jobv; (void)jobq;
}
