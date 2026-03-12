/* CGBCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgbcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgbcon_(char * norm, int * n, int * kl, int * ku, float _Complex * ab, int * ldab, int * ipiv, float * anorm, float * rcond, float _Complex * work, float * rwork, int * info) {
    (void)norm;
    (void)n;
    (void)kl;
    (void)ku;
    (void)ab;
    (void)ldab;
    (void)ipiv;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cgbcon: C alias for Fortran-convention cgbcon_ */
FBR_EXPORT void cgbcon(char * norm, int * n, int * kl, int * ku, float _Complex * ab, int * ldab, int * ipiv, float * anorm, float * rcond, float _Complex * work, float * rwork, int * info) {
    cgbcon_(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, rwork, info);
}
