/* ZGELQF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgelqf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgelqf_(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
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

/* zgelqf: C alias for Fortran-convention zgelqf_ */
FBR_EXPORT void zgelqf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zgelqf_(m, n, a, lda, tau, work, lwork, info);
}
