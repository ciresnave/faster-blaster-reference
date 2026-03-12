/* DORGR2: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dorgr2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dorgr2_(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info) {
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

/* dorgr2: C alias for Fortran-convention dorgr2_ */
FBR_EXPORT void dorgr2(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info) {
    dorgr2_(m, n, k, a, lda, tau, work, info);
}
