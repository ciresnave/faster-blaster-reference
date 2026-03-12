/* DORGL2: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dorgl2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dorgl2_(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info) {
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

/* dorgl2: C alias for Fortran-convention dorgl2_ */
FBR_EXPORT void dorgl2(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info) {
    dorgl2_(m, n, k, a, lda, tau, work, info);
}
