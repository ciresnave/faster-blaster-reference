/* CSYTRD: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* csytrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void csytrd_(char * uplo, int * n, float _Complex * a, int * lda, float _Complex * d, float _Complex * e, float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)d;
    (void)e;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* csytrd: C alias for Fortran-convention csytrd_ */
FBR_EXPORT void csytrd(char * uplo, int * n, float _Complex * a, int * lda, float _Complex * d, float _Complex * e, float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    csytrd_(uplo, n, a, lda, d, e, tau, work, lwork, info);
}
