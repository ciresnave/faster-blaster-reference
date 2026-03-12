/* CPPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpptrs_(const char *uplo, const int *n, const int *nrhs, const float _Complex *ap, float _Complex *b,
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

/* cpptrs: no-underscore C alias for Fortran-convention cpptrs_ */
FBR_EXPORT void cpptrs(const char *uplo, const int *n, const int *nrhs, const float _Complex *ap, float _Complex *b,
             const int *ldb, int *info) {
    cpptrs_(uplo, n, nrhs, ap, b, ldb, info);
}
