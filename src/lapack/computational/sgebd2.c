/* SGEBD2: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sgebd2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sgebd2_(int * m, int * n, float * a, int * lda, float * d, float * e, float * tauq, float * taup, float * work, int * info) {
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

/* sgebd2: C alias for Fortran-convention sgebd2_ */
FBR_EXPORT void sgebd2(int * m, int * n, float * a, int * lda, float * d, float * e, float * tauq, float * taup, float * work, int * info) {
    sgebd2_(m, n, a, lda, d, e, tauq, taup, work, info);
}
