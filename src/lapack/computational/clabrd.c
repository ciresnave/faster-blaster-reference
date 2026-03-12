/* CLABRD: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* clabrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void clabrd_(int * m, int * n, int * nb, float _Complex * a, int * lda, float * d, float * e, float _Complex * tauq, float _Complex * taup, float _Complex * x, int * ldx, float _Complex * y, int * ldy) {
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

/* clabrd: C alias for Fortran-convention clabrd_ */
FBR_EXPORT void clabrd(int * m, int * n, int * nb, float _Complex * a, int * lda, float * d, float * e, float _Complex * tauq, float _Complex * taup, float _Complex * x, int * ldx, float _Complex * y, int * ldy) {
    clabrd_(m, n, nb, a, lda, d, e, tauq, taup, x, ldx, y, ldy);
}
