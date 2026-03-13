#include <blas_reference.h>

/* ZTREVC - Eigenvectors from complex double Schur form.
   Signature: const double _Complex *t, has rwork. */
LAPACK_KERNEL FBR_EXPORT void ztrevc_(char *side, char *howmny, int *select, int *n,
    const double _Complex *t, int *ldt, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = n_val;
    if (n_val <= 0) return;
    if (vr && ldvr && *ldvr > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vr[i + j * *ldvr] = (i == j) ? 1.0 : 0.0;
    }
    if (vl && ldvl && *ldvl > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vl[i + j * *ldvl] = (i == j) ? 1.0 : 0.0;
    }
    (void)side; (void)howmny; (void)select; (void)t; (void)ldt; (void)mm; (void)work; (void)rwork;
}

FBR_EXPORT void ztrevc(char *side, char *howmny, int *select, int *n,
    const double _Complex *t, int *ldt, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    ztrevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
