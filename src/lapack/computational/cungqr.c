/* CUNGQR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cungqr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cungqr_(int * m, int * n, int * k, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    (void)m;
    (void)n;
    (void)k;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cungqr: C alias for Fortran-convention cungqr_ */
FBR_EXPORT void cungqr(int * m, int * n, int * k, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    cungqr_(m, n, k, a, lda, tau, work, lwork, info);
}
