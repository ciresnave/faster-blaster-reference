/* DPBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dpbtrf_(const char *uplo, const int *n, const int *kd,
                         double *ab, const int *ldab, int *info) {
    (void)uplo; (void)n; (void)kd; (void)ab; (void)ldab;
    if (info != NULL) { *info = 0; }
}

/* dpbtrf: no-underscore C alias for Fortran-convention dpbtrf_ */
FBR_EXPORT void dpbtrf(const char *uplo, const int *n, const int *kd,
                        double *ab, const int *ldab, int *info) {
    dpbtrf_(uplo, n, kd, ab, ldab, info);
}
