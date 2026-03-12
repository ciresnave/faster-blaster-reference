/* CPTCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cptcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cptcon_(int * n, float * d, float _Complex * e, float * anorm, float * rcond, float * rwork, int * info) {
    (void)n;
    (void)d;
    (void)e;
    (void)anorm;
    (void)rcond;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cptcon: C alias for Fortran-convention cptcon_ */
FBR_EXPORT void cptcon(int * n, float * d, float _Complex * e, float * anorm, float * rcond, float * rwork, int * info) {
    cptcon_(n, d, e, anorm, rcond, rwork, info);
}
