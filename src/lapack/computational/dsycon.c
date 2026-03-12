/* DSYCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dsycon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dsycon_(char * uplo, int * n, double * a, int * lda, int * ipiv, double * anorm, double * rcond, double * work, int * iwork, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)ipiv;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)iwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* dsycon: C alias for Fortran-convention dsycon_ */
FBR_EXPORT void dsycon(char * uplo, int * n, double * a, int * lda, int * ipiv, double * anorm, double * rcond, double * work, int * iwork, int * info) {
    dsycon_(uplo, n, a, lda, ipiv, anorm, rcond, work, iwork, info);
}
