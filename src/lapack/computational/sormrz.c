/* SORMRZ: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sormrz_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sormrz_(char * side, char * trans, int * m, int * n, int * k, int * l, const float * a, int * lda, const float * tau, float * c, int * ldc, float * work, int * lwork, int * info) {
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

/* sormrz: C alias for Fortran-convention sormrz_ */
FBR_EXPORT void sormrz(char * side, char * trans, int * m, int * n, int * k, int * l, const float * a, int * lda, const float * tau, float * c, int * ldc, float * work, int * lwork, int * info) {
    sormrz_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info);
}
