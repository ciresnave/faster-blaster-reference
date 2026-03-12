/* DPBTRS: LAPACK Computational Routine - stub */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const double *ab, const int *ldab,
             double *b, const int *ldb, int *info) {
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

/* dpbtrs: no-underscore C alias for Fortran-convention dpbtrs_ */
FBR_EXPORT void dpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const double *ab, const int *ldab,
             double *b, const int *ldb, int *info) {
    dpbtrs_(uplo, n, kd, nrhs, ab, ldab, b, ldb, info);
}
