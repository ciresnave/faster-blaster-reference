/* SPBEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* spbequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void spbequ_(char * uplo, int * n, int * kd, float * ab, int * ldab, float * s, float * scond, float * amax, int * info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)ab;
    (void)ldab;
    (void)s;
    (void)scond;
    (void)amax;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* spbequ: C alias for Fortran-convention spbequ_ */
FBR_EXPORT void spbequ(char * uplo, int * n, int * kd, float * ab, int * ldab, float * s, float * scond, float * amax, int * info) {
    spbequ_(uplo, n, kd, ab, ldab, s, scond, amax, info);
}
