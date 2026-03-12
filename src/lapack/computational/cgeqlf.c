/* CGEQLF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgeqlf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgeqlf_(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info) {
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

/* cgeqlf: C alias for Fortran-convention cgeqlf_ */
FBR_EXPORT void cgeqlf(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    cgeqlf_(m, n, a, lda, tau, work, lwork, info);
}
