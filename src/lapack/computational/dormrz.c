/* DORMRZ: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dormrz_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dormrz_(char * side, char * trans, int * m, int * n, int * k, int * l, const double * a, int * lda, const double * tau, double * c, int * ldc, double * work, int * lwork, int * info) {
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

/* dormrz: C alias for Fortran-convention dormrz_ */
FBR_EXPORT void dormrz(char * side, char * trans, int * m, int * n, int * k, int * l, const double * a, int * lda, const double * tau, double * c, int * ldc, double * work, int * lwork, int * info) {
    dormrz_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info);
}
