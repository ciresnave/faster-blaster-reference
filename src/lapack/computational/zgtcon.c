/* ZGTCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgtcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgtcon_(char * norm, int * n, double _Complex * dl, double _Complex * d, double _Complex * du, double _Complex * du2, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info) {
    (void)norm;
    (void)n;
    (void)dl;
    (void)d;
    (void)du;
    (void)du2;
    (void)ipiv;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zgtcon: C alias for Fortran-convention zgtcon_ */
FBR_EXPORT void zgtcon(char * norm, int * n, double _Complex * dl, double _Complex * d, double _Complex * du, double _Complex * du2, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info) {
    zgtcon_(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, info);
}
