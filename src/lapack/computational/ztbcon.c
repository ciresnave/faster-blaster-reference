/* ZTBCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztbcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztbcon_(char * norm, char * uplo, char * diag, int * n, int * kd, double _Complex * ab, int * ldab, double * rcond, double _Complex * work, double * rwork, int * info) {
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

/* ztbcon: C alias for Fortran-convention ztbcon_ */
FBR_EXPORT void ztbcon(char * norm, char * uplo, char * diag, int * n, int * kd, double _Complex * ab, int * ldab, double * rcond, double _Complex * work, double * rwork, int * info) {
    ztbcon_(norm, uplo, diag, n, kd, ab, ldab, rcond, work, rwork, info);
}
