/* CHETRF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* chetrf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void chetrf_(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float _Complex * work, int * lwork, int * info) {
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

/* chetrf: C alias for Fortran-convention chetrf_ */
FBR_EXPORT void chetrf(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float _Complex * work, int * lwork, int * info) {
    chetrf_(uplo, n, a, lda, ipiv, work, lwork, info);
}
