/* SPPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void spptrs_(const char *uplo, const int *n, const int *nrhs, const float *ap, float *b, const int *ldb, int *info) {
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

/* spptrs: no-underscore C alias for Fortran-convention spptrs_ */
FBR_EXPORT void spptrs(const char *uplo, const int *n, const int *nrhs, const float *ap, float *b, const int *ldb, int *info) {
    spptrs_(uplo, n, nrhs, ap, b, ldb, info);
}
