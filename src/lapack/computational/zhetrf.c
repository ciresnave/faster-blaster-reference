/* ZHETRF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zhetrf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zhetrf_(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double _Complex * work, int * lwork, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)ipiv;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zhetrf: C alias for Fortran-convention zhetrf_ */
FBR_EXPORT void zhetrf(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double _Complex * work, int * lwork, int * info) {
    zhetrf_(uplo, n, a, lda, ipiv, work, lwork, info);
}
