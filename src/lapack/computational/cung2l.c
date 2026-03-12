/* CUNG2L: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cung2l_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cung2l_(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info) {
    (void)m;
    (void)n;
    (void)k;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cung2l: C alias for Fortran-convention cung2l_ */
FBR_EXPORT void cung2l(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info) {
    cung2l_(m, n, k, a, lda, tau, work, info);
}
