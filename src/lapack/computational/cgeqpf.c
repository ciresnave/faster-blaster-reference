/* CGEQPF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cgeqpf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cgeqpf_(int * m, int * n, float _Complex * a, int * lda, int * jpvt, float _Complex * tau, float _Complex * work, float * rwork, int * info) {
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)jpvt;
    (void)tau;
    (void)work;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cgeqpf: C alias for Fortran-convention cgeqpf_ */
FBR_EXPORT void cgeqpf(int * m, int * n, float _Complex * a, int * lda, int * jpvt, float _Complex * tau, float _Complex * work, float * rwork, int * info) {
    cgeqpf_(m, n, a, lda, jpvt, tau, work, rwork, info);
}
