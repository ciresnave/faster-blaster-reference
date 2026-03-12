/* CSYCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* csycon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void csycon_(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float * anorm, float * rcond, float _Complex * work, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)ipiv;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* csycon: C alias for Fortran-convention csycon_ */
FBR_EXPORT void csycon(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float * anorm, float * rcond, float _Complex * work, int * info) {
    csycon_(uplo, n, a, lda, ipiv, anorm, rcond, work, info);
}
