/* CGEHRD: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgehrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgehrd_(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info) {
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

/* cgehrd: C alias for Fortran-convention cgehrd_ */
FBR_EXPORT void cgehrd(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    cgehrd_(n, ilo, ihi, a, lda, tau, work, lwork, info);
}
