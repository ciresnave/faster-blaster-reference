/* SORGR2: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sorgr2_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sorgr2_(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info) {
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

/* sorgr2: C alias for Fortran-convention sorgr2_ */
FBR_EXPORT void sorgr2(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info) {
    sorgr2_(m, n, k, a, lda, tau, work, info);
}
