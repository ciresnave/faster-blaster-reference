/* ZGBCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgbcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgbcon_(char * norm, int * n, int * kl, int * ku, double _Complex * ab, int * ldab, int * ipiv, double * anorm, double * rcond, double _Complex * work, double * rwork, int * info) {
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

/* zgbcon: C alias for Fortran-convention zgbcon_ */
FBR_EXPORT void zgbcon(char * norm, int * n, int * kl, int * ku, double _Complex * ab, int * ldab, int * ipiv, double * anorm, double * rcond, double _Complex * work, double * rwork, int * info) {
    zgbcon_(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, rwork, info);
}
