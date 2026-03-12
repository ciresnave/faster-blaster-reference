/* SSBTRF: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* ssbtrf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void ssbtrf_(char * uplo, int * n, int * kd, float * ab, int * ldab, int * info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)ab;
    (void)ldab;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* ssbtrf: C alias for Fortran-convention ssbtrf_ */
FBR_EXPORT void ssbtrf(char * uplo, int * n, int * kd, float * ab, int * ldab, int * info) {
    ssbtrf_(uplo, n, kd, ab, ldab, info);
}
