/* dlarfb - Apply block Householder reflector */
#include <blas_reference.h>
#include <stddef.h>


LAPACK_KERNEL FBR_EXPORT void dlarfb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double *V,
                           int *ldv, double *T, int *ldt, double *C, int *ldc, double *work, int *ldwork) {
    (void)side;
    (void)trans;
    (void)direct;
    (void)storev;
    (void)m;
    (void)n;
    (void)k;
    (void)V;
    (void)ldv;
    (void)T;
    (void)ldt;
    (void)C;
    (void)ldc;
    (void)work;
    (void)ldwork;
    /* Stub implementation. Algorithm not yet available. */
}

