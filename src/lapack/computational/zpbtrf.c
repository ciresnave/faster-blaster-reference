/* ZPBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpbtrf_(const char *uplo, const int *n, const int *kd,
                         double _Complex *ab, const int *ldab, int *info) {
    (void)uplo; (void)n; (void)kd; (void)ab; (void)ldab;
    if (info != NULL) { *info = 0; }
}

/* zpbtrf: no-underscore C alias for Fortran-convention zpbtrf_ */
FBR_EXPORT void zpbtrf(const char *uplo, const int *n, const int *kd,
                        double _Complex *ab, const int *ldab, int *info) {
    zpbtrf_(uplo, n, kd, ab, ldab, info);
}
