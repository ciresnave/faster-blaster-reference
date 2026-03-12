/* CUNMLQ: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cunmlq_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cunmlq_(char * side, char * trans, int * m, int * n, int * k, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info) {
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

/* cunmlq: C alias for Fortran-convention cunmlq_ */
FBR_EXPORT void cunmlq(char * side, char * trans, int * m, int * n, int * k, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info) {
    cunmlq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}
