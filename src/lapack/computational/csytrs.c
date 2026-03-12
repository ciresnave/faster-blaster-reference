/* CSYTRS: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* csytrs_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void csytrs_(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info) {
    (void)uplo;
    (void)n;
    (void)nrhs;
    (void)a;
    (void)lda;
    (void)ipiv;
    (void)b;
    (void)ldb;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* csytrs: C alias for Fortran-convention csytrs_ */
FBR_EXPORT void csytrs(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info) {
    csytrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}
