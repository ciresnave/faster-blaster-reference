/* ZPTCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zptcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zptcon_(int * n, double * d, double _Complex * e, double * anorm, double * rcond, double * rwork, int * info) {
    (void)n;
    (void)d;
    (void)e;
    (void)anorm;
    (void)rcond;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zptcon: C alias for Fortran-convention zptcon_ */
FBR_EXPORT void zptcon(int * n, double * d, double _Complex * e, double * anorm, double * rcond, double * rwork, int * info) {
    zptcon_(n, d, e, anorm, rcond, rwork, info);
}
