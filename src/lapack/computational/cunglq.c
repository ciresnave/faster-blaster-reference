/* CUNGLQ: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cunglq_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cunglq_(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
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

/* cunglq: C alias for Fortran-convention cunglq_ */
FBR_EXPORT void cunglq(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info) {
    cunglq_(m, n, k, a, lda, tau, work, lwork, info);
}
