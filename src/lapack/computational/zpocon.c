/* ZPOCON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zpocon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zpocon_(char * uplo, int * n, double _Complex * a, int * lda, double * anorm, double * rcond, double _Complex * work, double * rwork, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)rwork;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zpocon: C alias for Fortran-convention zpocon_ */
FBR_EXPORT void zpocon(char * uplo, int * n, double _Complex * a, int * lda, double * anorm, double * rcond, double _Complex * work, double * rwork, int * info) {
    zpocon_(uplo, n, a, lda, anorm, rcond, work, rwork, info);
}
