/* SPPCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sppcon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sppcon_(char * uplo, int * n, const float * ap, float * anorm, float * rcond, float * work, int * iwork, int * info) {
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

/* sppcon: C alias for Fortran-convention sppcon_ */
FBR_EXPORT void sppcon(char * uplo, int * n, const float * ap, float * anorm, float * rcond, float * work, int * iwork, int * info) {
    sppcon_(uplo, n, ap, anorm, rcond, work, iwork, info);
}
