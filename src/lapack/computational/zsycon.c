/* ZSYCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zsycon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zsycon_(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info) {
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

/* zsycon: C alias for Fortran-convention zsycon_ */
FBR_EXPORT void zsycon(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info) {
    zsycon_(uplo, n, a, lda, ipiv, anorm, rcond, work, info);
}
