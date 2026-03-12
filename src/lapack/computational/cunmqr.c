/* CUNMQR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cunmqr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cunmqr_(char * side, char * trans, int * m, int * n, int * k, float _Complex * a, int * lda, float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info) {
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

/* cunmqr: C alias for Fortran-convention cunmqr_ */
FBR_EXPORT void cunmqr(char * side, char * trans, int * m, int * n, int * k, float _Complex * a, int * lda, float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info) {
    cunmqr_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}
