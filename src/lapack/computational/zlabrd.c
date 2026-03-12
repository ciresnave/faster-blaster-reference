/* ZLABRD: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zlabrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zlabrd_(int * m, int * n, int * nb, double _Complex * a, int * lda, double * d, double * e, double _Complex * tauq, double _Complex * taup, double _Complex * x, int * ldx, double _Complex * y, int * ldy) {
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

/* zlabrd: C alias for Fortran-convention zlabrd_ */
FBR_EXPORT void zlabrd(int * m, int * n, int * nb, double _Complex * a, int * lda, double * d, double * e, double _Complex * tauq, double _Complex * taup, double _Complex * x, int * ldx, double _Complex * y, int * ldy) {
    zlabrd_(m, n, nb, a, lda, d, e, tauq, taup, x, ldx, y, ldy);
}
