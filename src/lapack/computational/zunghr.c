/* ZUNGHR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zunghr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zunghr_(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    (void)n;
    (void)ilo;
    (void)ihi;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zunghr: C alias for Fortran-convention zunghr_ */
FBR_EXPORT void zunghr(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zunghr_(n, ilo, ihi, a, lda, tau, work, lwork, info);
}
