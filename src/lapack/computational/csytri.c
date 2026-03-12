/* CSYTRI: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* csytri_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void csytri_(char * uplo, int * n, float _Complex * a, int * lda, const int * ipiv, float _Complex * work, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)ipiv;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* csytri: C alias for Fortran-convention csytri_ */
FBR_EXPORT void csytri(char * uplo, int * n, float _Complex * a, int * lda, const int * ipiv, float _Complex * work, int * info) {
    csytri_(uplo, n, a, lda, ipiv, work, info);
}
