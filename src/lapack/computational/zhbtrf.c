/* ZHBTRF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zhbtrf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zhbtrf_(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, int * info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)ab;
    (void)ldab;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zhbtrf: C alias for Fortran-convention zhbtrf_ */
FBR_EXPORT void zhbtrf(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, int * info) {
    zhbtrf_(uplo, n, kd, ab, ldab, info);
}
