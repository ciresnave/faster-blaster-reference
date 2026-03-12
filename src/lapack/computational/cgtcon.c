/* CGTCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgtcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgtcon_(char * norm, int * n, float _Complex * dl, float _Complex * d, float _Complex * du, float _Complex * du2, int * ipiv, float * anorm, float * rcond, float _Complex * work, int * info) {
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

/* cgtcon: C alias for Fortran-convention cgtcon_ */
FBR_EXPORT void cgtcon(char * norm, int * n, float _Complex * dl, float _Complex * d, float _Complex * du, float _Complex * du2, int * ipiv, float * anorm, float * rcond, float _Complex * work, int * info) {
    cgtcon_(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, info);
}
