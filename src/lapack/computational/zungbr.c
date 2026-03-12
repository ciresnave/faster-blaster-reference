/* ZUNGBR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zungbr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zungbr_(char * vect, int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    (void)vect;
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

/* zungbr: C alias for Fortran-convention zungbr_ */
FBR_EXPORT void zungbr(char * vect, int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zungbr_(vect, m, n, k, a, lda, tau, work, lwork, info);
}
