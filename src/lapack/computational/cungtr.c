/* CUNGTR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cungtr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cungtr_(char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cungtr: C alias for Fortran-convention cungtr_ */
FBR_EXPORT void cungtr(char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    cungtr_(uplo, n, a, lda, tau, work, lwork, info);
}
