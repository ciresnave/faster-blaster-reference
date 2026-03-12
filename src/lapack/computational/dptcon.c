/* DPTCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dptcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dptcon_(int * n, double * d, double * e, double * anorm, double * rcond, double * work, int * info) {
    (void)n;
    (void)d;
    (void)e;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* dptcon: C alias for Fortran-convention dptcon_ */
FBR_EXPORT void dptcon(int * n, double * d, double * e, double * anorm, double * rcond, double * work, int * info) {
    dptcon_(n, d, e, anorm, rcond, work, info);
}
