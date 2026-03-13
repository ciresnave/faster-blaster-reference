#include <blas_reference.h>

/* CTGEVC - Generalized eigenvectors from complex Schur form (reference placeholder).
   Signature: const on s, p; has rwork. */
LAPACK_KERNEL FBR_EXPORT void ctgevc_(char *side, char *howmny, int *select, int *n,
    const float _Complex *s, int *lds, const float _Complex *p, int *ldp,
    float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    (void)side; (void)howmny; (void)select;
    (void)s; (void)lds; (void)p; (void)ldp;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work; (void)rwork;
}

FBR_EXPORT void ctgevc(char *side, char *howmny, int *select, int *n,
    const float _Complex *s, int *lds, const float _Complex *p, int *ldp,
    float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
    int *mm, int *m, float _Complex *work, float *rwork, int *info) {
    ctgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, rwork, info);
}
