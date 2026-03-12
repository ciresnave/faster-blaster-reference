/* CUNGR2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cungr2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cungr2_(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info) {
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

/* cungr2: C alias for Fortran-convention cungr2_ */
FBR_EXPORT void cungr2(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info) {
    cungr2_(m, n, k, a, lda, tau, work, info);
}
