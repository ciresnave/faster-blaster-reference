/* ZSYTRS: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zsytrs_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zsytrs_(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info) {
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

/* zsytrs: C alias for Fortran-convention zsytrs_ */
FBR_EXPORT void zsytrs(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info) {
    zsytrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}
