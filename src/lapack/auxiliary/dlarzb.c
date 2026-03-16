/* dlarzb - Apply block reflector (double real, same algorithm as dlarfb) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k,
                                   double *v, int *ldv, double *t, int *ldt, double *c, int *ldc, double *work,
                                   int *ldwork) {
    /* Delegate to dlarfb_ which implements the same algorithm */
    extern void dlarfb_(char *, char *, char *, char *, int *, int *, int *, double *, int *, double *, int *, double *,
                        int *, double *, int *);
    dlarfb_(side, trans, direct, storev, m, n, k, v, ldv, t, ldt, c, ldc, work, ldwork);
}

FBR_EXPORT void dlarzb(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double *v, int *ldv,
                       double *t, int *ldt, double *c, int *ldc, double *work, int *ldwork) {
    dlarzb_(side, trans, direct, storev, m, n, k, v, ldv, t, ldt, c, ldc, work, ldwork);
}
