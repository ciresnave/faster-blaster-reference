/* ZUNGRQ: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zungrq_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zungrq_(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info) {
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

/* zungrq: C alias for Fortran-convention zungrq_ */
FBR_EXPORT void zungrq(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zungrq_(m, n, k, a, lda, tau, work, lwork, info);
}
