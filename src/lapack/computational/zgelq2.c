/* ZGELQ2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgelq2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgelq2_(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info) {
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zgelq2: C alias for Fortran-convention zgelq2_ */
FBR_EXPORT void zgelq2(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info) {
    zgelq2_(m, n, a, lda, tau, work, info);
}
