/* SPTCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sptcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sptcon_(int * n, float * d, float * e, float * anorm, float * rcond, float * work, int * info) {
    (void)n;
    (void)d;
    (void)e;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* sptcon: C alias for Fortran-convention sptcon_ */
FBR_EXPORT void sptcon(int * n, float * d, float * e, float * anorm, float * rcond, float * work, int * info) {
    sptcon_(n, d, e, anorm, rcond, work, info);
}
