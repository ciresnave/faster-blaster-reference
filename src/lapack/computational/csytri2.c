/* CSYTRI2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* csytri2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void csytri2_(char * uplo, int * n, float _Complex * a, int * lda, const int * ipiv, float _Complex * work, int * lwork, int * info) {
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

/* csytri2: C alias for Fortran-convention csytri2_ */
FBR_EXPORT void csytri2(char * uplo, int * n, float _Complex * a, int * lda, const int * ipiv, float _Complex * work, int * lwork, int * info) {
    csytri2_(uplo, n, a, lda, ipiv, work, lwork, info);
}
