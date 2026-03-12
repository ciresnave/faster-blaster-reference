/* CPOCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cpocon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cpocon_(char * uplo, int * n, float _Complex * a, int * lda, float * anorm, float * rcond, float _Complex * work, float * rwork, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cpocon: C alias for Fortran-convention cpocon_ */
FBR_EXPORT void cpocon(char * uplo, int * n, float _Complex * a, int * lda, float * anorm, float * rcond, float _Complex * work, float * rwork, int * info) {
    cpocon_(uplo, n, a, lda, anorm, rcond, work, rwork, info);
}
