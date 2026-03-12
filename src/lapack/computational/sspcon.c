/* SSPCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sspcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sspcon_(char * uplo, int * n, const float * ap, const int * ipiv, float * anorm, float * rcond, float * work, int * iwork, int * info) {
    (void)uplo;
    (void)n;
    (void)ap;
    (void)ipiv;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)iwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* sspcon: C alias for Fortran-convention sspcon_ */
FBR_EXPORT void sspcon(char * uplo, int * n, const float * ap, const int * ipiv, float * anorm, float * rcond, float * work, int * iwork, int * info) {
    sspcon_(uplo, n, ap, ipiv, anorm, rcond, work, iwork, info);
}
