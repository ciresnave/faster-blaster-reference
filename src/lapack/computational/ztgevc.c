#include <blas_reference.h>

/* ZTGEVC - Generalized eigenvectors from complex double Schur form (reference placeholder).
   Signature: const on s, p; has rwork. */
LAPACK_KERNEL FBR_EXPORT void ztgevc_(char *side, char *howmny, int *select, int *n,
    const double _Complex *s, int *lds, const double _Complex *p, int *ldp,
    double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    (void)side; (void)howmny; (void)select;
    (void)s; (void)lds; (void)p; (void)ldp;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)rwork;
}

FBR_EXPORT void ztgevc(char *side, char *howmny, int *select, int *n,
    const double _Complex *s, int *lds, const double _Complex *p, int *ldp,
    double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
    int *mm, int *m, double _Complex *work, double *rwork, int *info) {
    ztgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
