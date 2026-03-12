/* ZPPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpptrs_(const char *uplo, const int *n, const int *nrhs, const double _Complex *ap, double _Complex *b,
             const int *ldb, int *info) {
    (void)uplo;
    (void)n;
    (void)nrhs;
    (void)ap;
    (void)b;
    (void)ldb;
    if (info != NULL) {
        *info = 0;
    } /* stub: not yet implemented */
}

/* zpptrs: no-underscore C alias for Fortran-convention zpptrs_ */
FBR_EXPORT void zpptrs(const char *uplo, const int *n, const int *nrhs, const double _Complex *ap, double _Complex *b,
             const int *ldb, int *info) {
    zpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}
