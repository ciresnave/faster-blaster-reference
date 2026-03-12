/* DORMR3: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dormr3_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dormr3_(char * side, char * trans, int * m, int * n, int * k, int * l, const double * a, int * lda, const double * tau, double * c, int * ldc, double * work, int * info) {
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

/* dormr3: C alias for Fortran-convention dormr3_ */
FBR_EXPORT void dormr3(char * side, char * trans, int * m, int * n, int * k, int * l, const double * a, int * lda, const double * tau, double * c, int * ldc, double * work, int * info) {
    dormr3_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info);
}
