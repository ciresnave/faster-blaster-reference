/* ZPPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpptrf_(const char *uplo, const int *n, double _Complex *ap, int *info) {
    (void)uplo; (void)n; (void)ap;
    if (info != NULL) { *info = 0; }
}

/* zpptrf: no-underscore C alias for Fortran-convention zpptrf_ */
FBR_EXPORT void zpptrf(const char *uplo, const int *n, double _Complex *ap, int *info) {
    zpptrf_(uplo, n, ap, info);
}
