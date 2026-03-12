/* ZGEQPF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgeqpf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgeqpf_(int * m, int * n, double _Complex * a, int * lda, int * jpvt, double _Complex * tau, double _Complex * work, double * rwork, int * info) {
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

/* zgeqpf: C alias for Fortran-convention zgeqpf_ */
FBR_EXPORT void zgeqpf(int * m, int * n, double _Complex * a, int * lda, int * jpvt, double _Complex * tau, double _Complex * work, double * rwork, int * info) {
    zgeqpf_(m, n, a, lda, jpvt, tau, work, rwork, info);
}
