/* SPBTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void spbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const float *ab, const int *ldab, float *b,
             const int *ldb, int *info) {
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

/* spbtrs: no-underscore C alias for Fortran-convention spbtrs_ */
FBR_EXPORT void spbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const float *ab, const int *ldab, float *b,
             const int *ldb, int *info) {
    spbtrs_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}
