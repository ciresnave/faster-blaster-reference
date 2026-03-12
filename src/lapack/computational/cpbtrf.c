/* CPBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpbtrf_(const char *uplo, const int *n, const int *kd,
                         float _Complex *ab, const int *ldab, int *info) {
    (void)uplo; (void)n; (void)kd; (void)ab; (void)ldab;
    if (info != NULL) { *info = 0; }
}

/* cpbtrf: no-underscore C alias for Fortran-convention cpbtrf_ */
FBR_EXPORT void cpbtrf(const char *uplo, const int *n, const int *kd,
                        float _Complex *ab, const int *ldab, int *info) {
    cpbtrf_(uplo, n, kd, ab, ldab, info);
}
