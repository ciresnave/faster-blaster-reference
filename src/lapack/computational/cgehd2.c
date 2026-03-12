/* CGEHD2: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgehd2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgehd2_(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info) {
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

/* cgehd2: C alias for Fortran-convention cgehd2_ */
FBR_EXPORT void cgehd2(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info) {
    cgehd2_(n, ilo, ihi, a, lda, tau, work, info);
}
