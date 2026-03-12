/* ZSYTRD: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zsytrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zsytrd_(char * uplo, int * n, double _Complex * a, int * lda, double _Complex * d, double _Complex * e, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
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

/* zsytrd: C alias for Fortran-convention zsytrd_ */
FBR_EXPORT void zsytrd(char * uplo, int * n, double _Complex * a, int * lda, double _Complex * d, double _Complex * e, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zsytrd_(uplo, n, a, lda, d, e, tau, work, lwork, info);
}
