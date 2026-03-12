/* ZUNMRZ: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zunmrz_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zunmrz_(char * side, char * trans, int * m, int * n, int * k, int * l, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info) {
    (void)side;
    (void)trans;
    (void)m;
    (void)n;
    (void)k;
    (void)l;
    (void)a;
    (void)lda;
    (void)tau;
    (void)c;
    (void)ldc;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zunmrz: C alias for Fortran-convention zunmrz_ */
FBR_EXPORT void zunmrz(char * side, char * trans, int * m, int * n, int * k, int * l, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info) {
    zunmrz_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info);
}
