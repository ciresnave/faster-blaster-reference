/* DORG2L: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dorg2l_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dorg2l_(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info) {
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

/* dorg2l: C alias for Fortran-convention dorg2l_ */
FBR_EXPORT void dorg2l(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info) {
    dorg2l_(m, n, k, a, lda, tau, work, info);
}
