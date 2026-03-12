/* CHBTRF: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* chbtrf_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void chbtrf_(char * uplo, int * n, int * kd, float _Complex * ab, int * ldab, int * info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)ab;
    (void)ldab;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* chbtrf: C alias for Fortran-convention chbtrf_ */
FBR_EXPORT void chbtrf(char * uplo, int * n, int * kd, float _Complex * ab, int * ldab, int * info) {
    chbtrf_(uplo, n, kd, ab, ldab, info);
}
