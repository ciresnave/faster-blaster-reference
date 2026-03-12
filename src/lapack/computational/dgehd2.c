/* DGEHD2: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dgehd2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dgehd2_(int * n, int * ilo, int * ihi, double * a, int * lda, double * tau, double * work, int * info) {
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

/* dgehd2: C alias for Fortran-convention dgehd2_ */
FBR_EXPORT void dgehd2(int * n, int * ilo, int * ihi, double * a, int * lda, double * tau, double * work, int * info) {
    dgehd2_(n, ilo, ihi, a, lda, tau, work, info);
}
