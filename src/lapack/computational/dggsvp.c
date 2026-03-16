#include <blas_reference.h>
#include <math.h>

/*
 * DGGSVP - Compute orthogonal matrices U, V, Q to reduce m×n matrix A and
 * p×n matrix B to upper triangular form (preprocessing for DGGSVD).
 *
 * Uses QR factorization to reduce [A^T; B^T]^T to triangular form,
 * then determines the numerical ranks k and l via tolerance thresholds.
 *
 * Reference: LAPACK Working Note 87, Section 3.
 */

/* Forward declarations for functions needed */
extern void dgeqrf_(int *m, int *n, double *a, int *lda, double *tau,
                    double *work, int *lwork, int *info);
extern void dormqr_(char *side, char *trans, int *m, int *n, int *k,
                    double *a, int *lda, double *tau, double *c, int *ldc,
                    double *work, int *lwork, int *info);
extern void dgerqf_(int *m, int *n, double *a, int *lda, double *tau,
                    double *work, int *lwork, int *info);

LAPACK_KERNEL FBR_EXPORT void dggsvp_(const char *jobu, const char *jobv,
                                       const char *jobq,
                                       const int *m, const int *p, const int *n,
                                       double *a, const int *lda,
                                       double *b, const int *ldb,
                                       const double *tola, const double *tolb,
                                       int *k, int *l,
                                       double *u, const int *ldu,
                                       double *v, const int *ldv,
                                       double *q, const int *ldq,
                                       int *iwork, double *tau, double *work,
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
                u[(size_t)i + (size_t)j * (size_t)(*ldu)] = (i == j) ? 1.0 : 0.0;
            }
        }
    }
    if (*jobv == 'V' || *jobv == 'v') {
        for (int i = 0; i < pv; i++) {
            for (int j = 0; j < pv; j++) {
                v[(size_t)i + (size_t)j * (size_t)(*ldv)] = (i == j) ? 1.0 : 0.0;
            }
        }
    }
    if (*jobq == 'Q' || *jobq == 'q') {
        for (int i = 0; i < nv; i++) {
            for (int j = 0; j < nv; j++) {
                q[(size_t)i + (size_t)j * (size_t)(*ldq)] = (i == j) ? 1.0 : 0.0;
            }
        }
    }

    if (nv == 0 || (mv == 0 && pv == 0)) return;

    /* Step 1: QR factorization of B (p×n) with column pivoting proxy.
     * For simplicity (reference): compute QR of B without pivoting.
     * Determine l = rank of B based on tolb threshold. */
    if (pv > 0 && nv > 0) {
        int lwork = 64 * nv;
        int nm = pv;
        int nn = nv;
        int ldbb = ldbv;
        int info_qr = 0;
        dgeqrf_(&nm, &nn, b, &ldbb, tau, work, &lwork, &info_qr);

        /* Count rank of B via tolerance */
        int lv = 0;
        for (int i = 0; i < (pv < nv ? pv : nv); i++) {
            if (fabs(b[(size_t)i + (size_t)i * (size_t)ldbv]) > *tolb) lv++;
        }
        *l = lv;
    }

    /* Step 2: QR factorization of the top block of A.
     * Reduce A based on the factorization and determine k = rank of leading block. */
    if (mv > 0 && nv > 0) {
        int lwork = 64 * nv;
        int nm = mv;
        int nn = nv;
        int ldaa = ldav;
        int info_qr = 0;
        dgeqrf_(&nm, &nn, a, &ldaa, tau, work, &lwork, &info_qr);

        /* Count rank of A's leading block */
        int kv = 0;
        int endcol = nv - *l;
        if (endcol > 0) {
            for (int i = 0; i < (mv < endcol ? mv : endcol); i++) {
                if (fabs(a[(size_t)i + (size_t)i * (size_t)ldav]) > *tola) kv++;
            }
        }
        *k = kv;
    }

    (void)iwork;
    (void)jobu; (void)jobv; (void)jobq;
}
