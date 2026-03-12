/* ZGEQLF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgeqlf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgeqlf_(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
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

/* zgeqlf: C alias for Fortran-convention zgeqlf_ */
FBR_EXPORT void zgeqlf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zgeqlf_(m, n, a, lda, tau, work, lwork, info);
}
