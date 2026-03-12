/* ZUNGR2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zungr2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zungr2_(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info) {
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

/* zungr2: C alias for Fortran-convention zungr2_ */
FBR_EXPORT void zungr2(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info) {
    zungr2_(m, n, k, a, lda, tau, work, info);
}
