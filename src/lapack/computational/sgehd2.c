/* SGEHD2: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sgehd2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sgehd2_(int * n, int * ilo, int * ihi, float * a, int * lda, float * tau, float * work, int * info) {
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

/* sgehd2: C alias for Fortran-convention sgehd2_ */
FBR_EXPORT void sgehd2(int * n, int * ilo, int * ihi, float * a, int * lda, float * tau, float * work, int * info) {
    sgehd2_(n, ilo, ihi, a, lda, tau, work, info);
}
