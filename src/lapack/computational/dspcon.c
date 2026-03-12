/* DSPCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dspcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dspcon_(char * uplo, int * n, const double * ap, const int * ipiv, double * anorm, double * rcond, double * work, int * iwork, int * info) {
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

/* dspcon: C alias for Fortran-convention dspcon_ */
FBR_EXPORT void dspcon(char * uplo, int * n, const double * ap, const int * ipiv, double * anorm, double * rcond, double * work, int * iwork, int * info) {
    dspcon_(uplo, n, ap, ipiv, anorm, rcond, work, iwork, info);
}
