/* CTPCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ctpcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ctpcon_(char * norm, char * uplo, char * diag, int * n, float _Complex * ap, float * rcond, float _Complex * work, float * rwork, int * info) {
    (void)norm;
    (void)uplo;
    (void)diag;
    (void)n;
    (void)ap;
    (void)rcond;
    (void)work;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* ctpcon: C alias for Fortran-convention ctpcon_ */
FBR_EXPORT void ctpcon(char * norm, char * uplo, char * diag, int * n, float _Complex * ap, float * rcond, float _Complex * work, float * rwork, int * info) {
    ctpcon_(norm, uplo, diag, n, ap, rcond, work, rwork, info);
}
