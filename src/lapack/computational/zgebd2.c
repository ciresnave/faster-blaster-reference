/* ZGEBD2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgebd2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgebd2_(int * m, int * n, double _Complex * a, int * lda, double * d, double * e, double _Complex * tauq, double _Complex * taup, double _Complex * work, int * info) {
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

/* zgebd2: C alias for Fortran-convention zgebd2_ */
FBR_EXPORT void zgebd2(int * m, int * n, double _Complex * a, int * lda, double * d, double * e, double _Complex * tauq, double _Complex * taup, double _Complex * work, int * info) {
    zgebd2_(m, n, a, lda, d, e, tauq, taup, work, info);
}
