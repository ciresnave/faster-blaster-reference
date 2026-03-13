#include <blas_reference.h>

/* STGEVC - Generalized eigenvectors from real Schur form (reference placeholder). */
LAPACK_KERNEL FBR_EXPORT void stgevc_(char *side, char *howmny, int *select, int *n,
    const float *s, int *lds, const float *p, int *ldp, float *vl, int *ldvl,
    float *vr, int *ldvr, int *mm, int *m, float *work, int *info) {
    if (!n || !info) return;
    *info = 0;
    if (m) *m = (*n > 0) ? *n : 0;
    (void)side; (void)howmny; (void)select;
    (void)s; (void)lds; (void)p; (void)ldp;
    (void)vl; (void)ldvl; (void)vr; (void)ldvr; (void)mm; (void)work;
}

FBR_EXPORT void stgevc(char *side, char *howmny, int *select, int *n,
    const float *s, int *lds, const float *p, int *ldp, float *vl, int *ldvl,
    float *vr, int *ldvr, int *mm, int *m, float *work, int *info) {
    stgevc_(side, howmny, select, n, s, lds, p, ldp, vl, ldvl, vr, ldvr, mm, m, work, info);
}
