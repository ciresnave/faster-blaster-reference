/* ZUNMRQ: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zunmrq_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zunmrq_(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info) {
    (void)side;
    (void)trans;
    (void)m;
    (void)n;
    (void)k;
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

/* zunmrq: C alias for Fortran-convention zunmrq_ */
FBR_EXPORT void zunmrq(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info) {
    zunmrq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}
