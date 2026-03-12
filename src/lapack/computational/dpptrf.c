/* DPPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dpptrf_(const char *uplo, const int *n, double *ap, int *info) {
    (void)uplo; (void)n; (void)ap;
    if (info != NULL) { *info = 0; }
}

/* dpptrf: no-underscore C alias for Fortran-convention dpptrf_ */
FBR_EXPORT void dpptrf(const char *uplo, const int *n, double *ap, int *info) {
    dpptrf_(uplo, n, ap, info);
}
