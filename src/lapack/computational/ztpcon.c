/* ZTPCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* ztpcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ztpcon_(char * norm, char * uplo, char * diag, int * n, double _Complex * ap, double * rcond, double _Complex * work, double * rwork, int * info) {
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

/* ztpcon: C alias for Fortran-convention ztpcon_ */
FBR_EXPORT void ztpcon(char * norm, char * uplo, char * diag, int * n, double _Complex * ap, double * rcond, double _Complex * work, double * rwork, int * info) {
    ztpcon_(norm, uplo, diag, n, ap, rcond, work, rwork, info);
}
