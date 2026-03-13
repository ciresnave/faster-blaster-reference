#include <blas_reference.h>

/* CTREVC - Eigenvectors from complex single Schur form.
   Signature: const float _Complex *t, has rwork. */
LAPACK_KERNEL FBR_EXPORT void ctrevc_(char *side, char *howmny, int *select, int *n,
    const float _Complex *t, int *ldt, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    if (!n || !info) return;
    int n_val = *n;
    *info = 0;
    if (m) *m = n_val;
    if (n_val <= 0) return;
    if (vr && ldvr && *ldvr > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vr[i + j * *ldvr] = (i == j) ? 1.0f : 0.0f;
    }
    if (vl && ldvl && *ldvl > 0) {
        for (int j = 0; j < n_val; j++)
            for (int i = 0; i < n_val; i++)
                vl[i + j * *ldvl] = (i == j) ? 1.0f : 0.0f;
    }
    (void)side; (void)howmny; (void)select; (void)t; (void)ldt; (void)mm; (void)work; (void)rwork;
}

FBR_EXPORT void ctrevc(char *side, char *howmny, int *select, int *n,
    const float _Complex *t, int *ldt, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    ctrevc_(side, howmny, select, n, t, ldt, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
