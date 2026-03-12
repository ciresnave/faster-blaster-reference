/* CSYTRF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* csytrf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void csytrf_(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float _Complex * work, int * lwork, int * info) {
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

/* csytrf: C alias for Fortran-convention csytrf_ */
FBR_EXPORT void csytrf(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float _Complex * work, int * lwork, int * info) {
    csytrf_(uplo, n, a, lda, ipiv, work, lwork, info);
}
