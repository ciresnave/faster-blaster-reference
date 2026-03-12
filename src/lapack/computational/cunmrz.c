/* CUNMRZ: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cunmrz_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cunmrz_(char * side, char * trans, int * m, int * n, int * k, int * l, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info) {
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

/* cunmrz: C alias for Fortran-convention cunmrz_ */
FBR_EXPORT void cunmrz(char * side, char * trans, int * m, int * n, int * k, int * l, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info) {
    cunmrz_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info);
}
