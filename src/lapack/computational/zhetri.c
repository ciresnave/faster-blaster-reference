/* ZHETRI: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zhetri_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zhetri_(char * uplo, int * n, double _Complex * a, int * lda, const int * ipiv, double _Complex * work, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)ipiv;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zhetri: C alias for Fortran-convention zhetri_ */
FBR_EXPORT void zhetri(char * uplo, int * n, double _Complex * a, int * lda, const int * ipiv, double _Complex * work, int * info) {
    zhetri_(uplo, n, a, lda, ipiv, work, info);
}
