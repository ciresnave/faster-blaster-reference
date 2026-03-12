/* ZGEHD2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgehd2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgehd2_(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info) {
    (void)n;
    (void)ilo;
    (void)ihi;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zgehd2: C alias for Fortran-convention zgehd2_ */
FBR_EXPORT void zgehd2(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info) {
    zgehd2_(n, ilo, ihi, a, lda, tau, work, info);
}
