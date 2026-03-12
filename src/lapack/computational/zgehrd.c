/* ZGEHRD: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zgehrd_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zgehrd_(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    (void)n;
    (void)ilo;
    (void)ihi;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zgehrd: C alias for Fortran-convention zgehrd_ */
FBR_EXPORT void zgehrd(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zgehrd_(n, ilo, ihi, a, lda, tau, work, lwork, info);
}
