/* CUNGRQ: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cungrq_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cungrq_(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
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

/* cungrq: C alias for Fortran-convention cungrq_ */
FBR_EXPORT void cungrq(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    cungrq_(m, n, k, a, lda, tau, work, lwork, info);
}
