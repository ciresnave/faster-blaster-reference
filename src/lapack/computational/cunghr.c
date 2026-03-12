/* CUNGHR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cunghr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cunghr_(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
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

/* cunghr: C alias for Fortran-convention cunghr_ */
FBR_EXPORT void cunghr(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    cunghr_(n, ilo, ihi, a, lda, tau, work, lwork, info);
}
