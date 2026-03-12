/* SORMR3: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sormr3_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sormr3_(char * side, char * trans, int * m, int * n, int * k, int * l, const float * a, int * lda, const float * tau, float * c, int * ldc, float * work, int * info) {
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
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* sormr3: C alias for Fortran-convention sormr3_ */
FBR_EXPORT void sormr3(char * side, char * trans, int * m, int * n, int * k, int * l, const float * a, int * lda, const float * tau, float * c, int * ldc, float * work, int * info) {
    sormr3_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info);
}
