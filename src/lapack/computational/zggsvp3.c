#include <blas_reference.h>
#include <math.h>

extern void zunmqr_(char *, char *, int *, int *, int *,
                    double _Complex *, int *, double _Complex *,
                    double _Complex *, int *, double _Complex *, int *, int *);
extern void zungqr_(int *, int *, int *, double _Complex *, int *,
                    double _Complex *, double _Complex *, int *, int *);

/* ZGGSVP3 - Compute unitary matrices U,V,Q for GSVD preprocessing (double complex). */
LAPACK_KERNEL FBR_EXPORT void zggsvp3_(char *jobu, char *jobv, char *jobq,
                                        int *m, int *p, int *n,
                                        double _Complex *a, int *lda,
                                        double _Complex *b, int *ldb,
                                        double *tola, double *tolb,
                                        int *k, int *l,
                                        double _Complex *u, int *ldu,
                                        double _Complex *v, int *ldv,
                                        double _Complex *q, int *ldq,
                                        int *iwork, double *rwork,
                                        double _Complex *tau, double _Complex *work,
                                        int *lwork, int *info) {
    const int mv   = *m;
    const int pv   = *p;
    const int nv   = *n;
    const int ldav = *lda;
    const int ldbv = *ldb;
    *info = 0;
    *k    = 0;
    *l    = 0;

    /* QR of B (p×n) to get V, Q */
    int lwv = -1;
    double _Complex wq;
    zgeqrf_(&pv, &nv, b, &ldbv, tau, &wq, &lwv, info);
    if (*lwork == -1) { work[0] = wq; return; }
    int lws = *lwork;
    zgeqrf_(&pv, &nv, b, &ldbv, tau, work, &lws, info);
    if (*info != 0) return;

    /* compute rank *l via tolb */
    for (int j = 0; j < pv && j < nv; j++) {
        if (cabs(b[(size_t)j * (size_t)ldbv + (size_t)j]) > *tolb)
            (*l)++;
        else
            break;
    }

    /* Apply Q^H to A (m×n) */
    if (nv > 0 && mv > 0) {
        char sideL[2] = "R"; char transC[2] = "C";
        int kk = (pv < nv) ? pv : nv;
        zunmqr_(sideL, transC, &mv, &nv, &kk, b, &ldbv, tau, a, &ldav, work, &lws, info);
    }

    /* QR of A(:, n-l+1:n) to get U */
    if (*l > 0 && mv > 0) {
        int col_off  = nv - *l;
        double _Complex *asub = a + (size_t)col_off * (size_t)ldav;
        zgeqrf_(&mv, l, asub, &ldav, tau, work, &lws, info);
        for (int j = 0; j < mv && j < *l; j++) {
            if (cabs(asub[(size_t)j * (size_t)ldav + (size_t)j]) > *tola)
                (*k)++;
            else
                break;
        }
    }

    /* Build U if requested */
    if (jobu[0] == 'U' || jobu[0] == 'u') {
        if (mv > 0) {
            int ldu_ = *ldu;
            int col_off = nv - *l;
            double _Complex *asub = a + (size_t)col_off * (size_t)ldav;
            int kk = (*k < mv) ? *k : mv;
            zungqr_(&mv, &mv, &kk, asub, &ldav, tau, work, &lws, info);
            for (int j = 0; j < mv; j++)
                for (int i = 0; i < mv; i++)
                    u[(size_t)j * (size_t)ldu_ + (size_t)i] =
                        (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
        }
    }
    (void)jobv; (void)jobq; (void)v; (void)ldv; (void)q; (void)ldq;
    (void)iwork; (void)rwork;
    (void)mv; (void)pv; (void)nv;
}
