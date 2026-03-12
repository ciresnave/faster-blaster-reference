/* CGEQL2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgeql2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgeql2_(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info) {
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cgeql2: C alias for Fortran-convention cgeql2_ */
FBR_EXPORT void cgeql2(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info) {
    cgeql2_(m, n, a, lda, tau, work, info);
}
