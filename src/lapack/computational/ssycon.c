/* SSYCON: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* ssycon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ssycon_(char * uplo, int * n, float * a, int * lda, int * ipiv, float * anorm, float * rcond, float * work, int * iwork, int * info) {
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

/* ssycon: C alias for Fortran-convention ssycon_ */
FBR_EXPORT void ssycon(char * uplo, int * n, float * a, int * lda, int * ipiv, float * anorm, float * rcond, float * work, int * iwork, int * info) {
    ssycon_(uplo, n, a, lda, ipiv, anorm, rcond, work, iwork, info);
}
