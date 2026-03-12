/* ZHETRS: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zhetrs_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zhetrs_(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info) {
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

/* zhetrs: C alias for Fortran-convention zhetrs_ */
FBR_EXPORT void zhetrs(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info) {
    zhetrs_(uplo, n, nrhs, a, lda, ipiv, b, ldb, info);
}
