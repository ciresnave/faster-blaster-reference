/* STZRZF: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* stzrzf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void stzrzf_(int * m, int * n, float * a, int * lda, float * tau, float * work, int * lwork, int * info) {
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* stzrzf: C alias for Fortran-convention stzrzf_ */
FBR_EXPORT void stzrzf(int * m, int * n, float * a, int * lda, float * tau, float * work, int * lwork, int * info) {
    stzrzf_(m, n, a, lda, tau, work, lwork, info);
}
