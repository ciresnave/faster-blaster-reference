/* ZPBTRS: LAPACK Computational Routine - stub */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const double _Complex *ab, const int *ldab,
             double _Complex *b, const int *ldb, int *info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)nrhs;
    (void)ab;
    (void)ldab;
    (void)b;
    (void)ldb;
    if (info != NULL) {
        *info = 0;
    } /* stub: not yet implemented */
}

/* zpbtrs: no-underscore C alias for Fortran-convention zpbtrs_ */
FBR_EXPORT void zpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const double _Complex *ab, const int *ldab,
             double _Complex *b, const int *ldb, int *info) {
    zpbtrs_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}
