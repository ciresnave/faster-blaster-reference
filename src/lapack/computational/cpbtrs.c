#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const float _Complex *ab, const int *ldab,
             float _Complex *b, const int *ldb, int *info) {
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

/* cpbtrs: no-underscore C alias for Fortran-convention cpbtrs_ */
FBR_EXPORT void cpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const float _Complex *ab, const int *ldab,
             float _Complex *b, const int *ldb, int *info) {
    cpbtrs_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}
