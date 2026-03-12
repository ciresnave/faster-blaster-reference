/* ZUNG2L: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zung2l_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zung2l_(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info) {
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

/* zung2l: C alias for Fortran-convention zung2l_ */
FBR_EXPORT void zung2l(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info) {
    zung2l_(m, n, k, a, lda, tau, work, info);
}
