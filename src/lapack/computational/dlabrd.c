/* DLABRD: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dlabrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dlabrd_(int * m, int * n, int * nb, double * a, int * lda, double * d, double * e, double * tauq, double * taup, double * x, int * ldx, double * y, int * ldy) {
    (void)m;
    (void)n;
    (void)nb;
    (void)a;
    (void)lda;
    (void)d;
    (void)e;
    (void)tauq;
    (void)taup;
    (void)x;
    (void)ldx;
    (void)y;
    (void)ldy;
    /* Not yet implemented */
}

/* dlabrd: C alias for Fortran-convention dlabrd_ */
FBR_EXPORT void dlabrd(int * m, int * n, int * nb, double * a, int * lda, double * d, double * e, double * tauq, double * taup, double * x, int * ldx, double * y, int * ldy) {
    dlabrd_(m, n, nb, a, lda, d, e, tauq, taup, x, ldx, y, ldy);
}
