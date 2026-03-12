/* SORG2L: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sorg2l_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sorg2l_(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info) {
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

/* sorg2l: C alias for Fortran-convention sorg2l_ */
FBR_EXPORT void sorg2l(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info) {
    sorg2l_(m, n, k, a, lda, tau, work, info);
}
