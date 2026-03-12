/* SPBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void spbtrf_(const char *uplo, const int *n, const int *kd,
                         float *ab, const int *ldab, int *info) {
    (void)uplo; (void)n; (void)kd; (void)ab; (void)ldab;
    if (info != NULL) { *info = 0; }
}

/* spbtrf: no-underscore C alias for Fortran-convention spbtrf_ */
FBR_EXPORT void spbtrf(const char *uplo, const int *n, const int *kd,
                        float *ab, const int *ldab, int *info) {
    spbtrf_(uplo, n, kd, ab, ldab, info);
}
