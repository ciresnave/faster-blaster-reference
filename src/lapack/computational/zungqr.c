/* ZUNGQR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zungqr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zungqr_(int * m, int * n, int * k, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    (void)m;
    (void)n;
    (void)k;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zungqr: C alias for Fortran-convention zungqr_ */
FBR_EXPORT void zungqr(int * m, int * n, int * k, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zungqr_(m, n, k, a, lda, tau, work, lwork, info);
}
