#include <blas_reference.h>

/* DTGEVC - Generalized eigenvectors from real double Schur form (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void dtgevc_(char *side, char *howmny, int *select, int *n,
    const double *s, int *lds, const double *p, int *ldp, double *vl, int *ldvl,
    double *vr, int *ldvr, int *mm, int *m, double *work, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    (void)side; (void)howmny; (void)select;
    (void)s; (void)lds; (void)p; (void)ldp;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work;
}

FBR_EXPORT void dtgevc(char *side, char *howmny, int *select, int *n,
    const double *s, int *lds, const double *p, int *ldp, double *vl, int *ldvl,
    double *vr, int *ldvr, int *mm, int *m, double *work, int *info) {
    dtgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, info);
}
