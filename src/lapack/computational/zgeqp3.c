/* ZGEQP3: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgeqp3_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgeqp3_(int * m, int * n, double _Complex * a, int * lda, int * jpvt, double _Complex * tau, double _Complex * work, int * lwork, double * rwork, int * info) {
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)jpvt;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zgeqp3: C alias for Fortran-convention zgeqp3_ */
FBR_EXPORT void zgeqp3(int * m, int * n, double _Complex * a, int * lda, int * jpvt, double _Complex * tau, double _Complex * work, int * lwork, double * rwork, int * info) {
    zgeqp3_(m, n, a, lda, jpvt, tau, work, lwork, rwork, info);
}
