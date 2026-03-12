/* DPPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dpptrs_(const char *uplo, const int *n, const int *nrhs, const double *ap, double *b, const int *ldb, int *info) {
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

/* dpptrs: no-underscore C alias for Fortran-convention dpptrs_ */
FBR_EXPORT void dpptrs(const char *uplo, const int *n, const int *nrhs, const double *ap, double *b, const int *ldb, int *info) {
    dpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}
