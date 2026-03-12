/* ZUNGTR: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zungtr_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zungtr_(char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zungtr: C alias for Fortran-convention zungtr_ */
FBR_EXPORT void zungtr(char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info) {
    zungtr_(uplo, n, a, lda, tau, work, lwork, info);
}
