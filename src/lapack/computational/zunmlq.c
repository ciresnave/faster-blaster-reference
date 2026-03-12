/* ZUNMLQ: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zunmlq_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zunmlq_(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info) {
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

/* zunmlq: C alias for Fortran-convention zunmlq_ */
FBR_EXPORT void zunmlq(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info) {
    zunmlq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}
