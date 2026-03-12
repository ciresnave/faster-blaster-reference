/* DSBTRF: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dsbtrf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dsbtrf_(char * uplo, int * n, int * kd, double * ab, int * ldab, int * info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)ab;
    (void)ldab;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* dsbtrf: C alias for Fortran-convention dsbtrf_ */
FBR_EXPORT void dsbtrf(char * uplo, int * n, int * kd, double * ab, int * ldab, int * info) {
    dsbtrf_(uplo, n, kd, ab, ldab, info);
}
