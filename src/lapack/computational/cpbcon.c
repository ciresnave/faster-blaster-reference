/* CPBCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cpbcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cpbcon_(char * uplo, int * n, int * kd, float _Complex * ab, int * ldab, float * anorm, float * rcond, float _Complex * work, float * rwork, int * info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)ab;
    (void)ldab;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cpbcon: C alias for Fortran-convention cpbcon_ */
FBR_EXPORT void cpbcon(char * uplo, int * n, int * kd, float _Complex * ab, int * ldab, float * anorm, float * rcond, float _Complex * work, float * rwork, int * info) {
    cpbcon_(uplo, n, kd, ab, ldab, anorm, rcond, work, rwork, info);
}
