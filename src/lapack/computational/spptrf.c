/* SPPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void spptrf_(const char *uplo, const int *n, float *ap, int *info) {
    (void)uplo; (void)n; (void)ap;
    if (info != NULL) { *info = 0; }
}

/* spptrf: no-underscore C alias for Fortran-convention spptrf_ */
FBR_EXPORT void spptrf(const char *uplo, const int *n, float *ap, int *info) {
    spptrf_(uplo, n, ap, info);
}
