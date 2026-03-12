/* ZHECON: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zhecon_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zhecon_(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info) {
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)ipiv;
    (void)anorm;
    (void)rcond;
    (void)work;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zhecon: C alias for Fortran-convention zhecon_ */
FBR_EXPORT void zhecon(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info) {
    zhecon_(uplo, n, a, lda, ipiv, anorm, rcond, work, info);
}
