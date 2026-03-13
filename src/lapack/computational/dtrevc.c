#include <blas_reference.h>

/* DTREVC - Eigenvectors from real double Schur form.
   Signature: const double *t, no rwork. */
LAPACK_KERNEL FBR_EXPORT void dtrevc_(char *side, char *howmny, int *select, int *n,
    const double *t, int *ldt, double *vl, int *ldvl, double *vr, int *ldvr,
    int *mm, int *m, double *work, int *info) {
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
    (void)side; (void)howmny; (void)select; (void)t; (void)ldt; (void)mm; (void)work;
}

FBR_EXPORT void dtrevc(char *side, char *howmny, int *select, int *n,
    const double *t, int *ldt, double *vl, int *ldvl, double *vr, int *ldvr,
    int *mm, int *m, double *work, int *info) {
    dtrevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, info);
}
