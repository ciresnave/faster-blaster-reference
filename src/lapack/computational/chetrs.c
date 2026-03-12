/* CHETRS: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* chetrs_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void chetrs_(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info) {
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

/* chetrs: C alias for Fortran-convention chetrs_ */
FBR_EXPORT void chetrs(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info) {
    chetrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}
