/* DGEBD2: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dgebd2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dgebd2_(int * m, int * n, double * a, int * lda, double * d, double * e, double * tauq, double * taup, double * work, int * info) {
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

/* dgebd2: C alias for Fortran-convention dgebd2_ */
FBR_EXPORT void dgebd2(int * m, int * n, double * a, int * lda, double * d, double * e, double * tauq, double * taup, double * work, int * info) {
    dgebd2_(m, n, a, lda, d, e, tauq, taup, work, info);
}
