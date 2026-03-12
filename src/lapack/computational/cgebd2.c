/* CGEBD2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgebd2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgebd2_(int * m, int * n, float _Complex * a, int * lda, float * d, float * e, float _Complex * tauq, float _Complex * taup, float _Complex * work, int * info) {
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)d;
    (void)e;
    (void)tauq;
    (void)taup;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cgebd2: C alias for Fortran-convention cgebd2_ */
FBR_EXPORT void cgebd2(int * m, int * n, float _Complex * a, int * lda, float * d, float * e, float _Complex * tauq, float _Complex * taup, float _Complex * work, int * info) {
    cgebd2_(m, n, a, lda, d, e, tauq, taup, work, info);
}
