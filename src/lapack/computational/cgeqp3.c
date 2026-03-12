/* CGEQP3: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgeqp3_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgeqp3_(int * m, int * n, float _Complex * a, int * lda, int * jpvt, float _Complex * tau, float _Complex * work, int * lwork, float * rwork, int * info) {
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

/* cgeqp3: C alias for Fortran-convention cgeqp3_ */
FBR_EXPORT void cgeqp3(int * m, int * n, float _Complex * a, int * lda, int * jpvt, float _Complex * tau, float _Complex * work, int * lwork, float * rwork, int * info) {
    cgeqp3_(m, n, a, lda, jpvt, tau, work, lwork, rwork, info);
}
