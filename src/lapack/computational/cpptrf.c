/* CPPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpptrf_(const char *uplo, const int *n, float _Complex *ap, int *info) {
    (void)uplo; (void)n; (void)ap;
    if (info != NULL) { *info = 0; }
}

/* cpptrf: no-underscore C alias for Fortran-convention cpptrf_ */
FBR_EXPORT void cpptrf(const char *uplo, const int *n, float _Complex *ap, int *info) {
    cpptrf_(uplo, n, ap, info);
}
