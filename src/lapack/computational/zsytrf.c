/* ZSYTRF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zsytrf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zsytrf_(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double _Complex * work, int * lwork, int * info) {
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

/* zsytrf: C alias for Fortran-convention zsytrf_ */
FBR_EXPORT void zsytrf(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double _Complex * work, int * lwork, int * info) {
    zsytrf_(uplo, n, a, lda, ipiv, work, lwork, info);
}
