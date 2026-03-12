/* DPPCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dppcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dppcon_(char * uplo, int * n, const double * ap, double * anorm, double * rcond, double * work, int * iwork, int * info) {
    (void)uplo;
    (void)n;
    (void)ap;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)iwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* dppcon: C alias for Fortran-convention dppcon_ */
FBR_EXPORT void dppcon(char * uplo, int * n, const double * ap, double * anorm, double * rcond, double * work, int * iwork, int * info) {
    dppcon_(uplo, n, ap, anorm, rcond, work, iwork, info);
}
