/* DTZRZF: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dtzrzf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dtzrzf_(int * m, int * n, double * a, int * lda, double * tau, double * work, int * lwork, int * info) {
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

/* dtzrzf: C alias for Fortran-convention dtzrzf_ */
FBR_EXPORT void dtzrzf(int * m, int * n, double * a, int * lda, double * tau, double * work, int * lwork, int * info) {
    dtzrzf_(m, n, a, lda, tau, work, lwork, info);
}
