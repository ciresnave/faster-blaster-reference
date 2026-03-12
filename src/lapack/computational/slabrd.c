/* SLABRD: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* slabrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void slabrd_(int * m, int * n, int * nb, float * a, int * lda, float * d, float * e, float * tauq, float * taup, float * x, int * ldx, float * y, int * ldy) {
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

/* slabrd: C alias for Fortran-convention slabrd_ */
FBR_EXPORT void slabrd(int * m, int * n, int * nb, float * a, int * lda, float * d, float * e, float * tauq, float * taup, float * x, int * ldx, float * y, int * ldy) {
    slabrd_(m, n, nb, a, lda, d, e, tauq, taup, x, ldx, y, ldy);
}
