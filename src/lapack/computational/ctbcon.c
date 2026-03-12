/* CTBCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctbcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctbcon_(char * norm, char * uplo, char * diag, int * n, int * kd, float _Complex * ab, int * ldab, float * rcond, float _Complex * work, float * rwork, int * info) {
    (void)norm;
    (void)uplo;
    (void)diag;
    (void)n;
    (void)kd;
    (void)ab;
    (void)ldab;
    (void)rcond;
    (void)work;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* ctbcon: C alias for Fortran-convention ctbcon_ */
FBR_EXPORT void ctbcon(char * norm, char * uplo, char * diag, int * n, int * kd, float _Complex * ab, int * ldab, float * rcond, float _Complex * work, float * rwork, int * info) {
    ctbcon_(norm, uplo, diag, n, kd, ab, ldab, rcond, work, rwork, info);
}
