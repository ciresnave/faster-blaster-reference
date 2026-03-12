/* CPBEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cpbequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cpbequ_(char * uplo, int * n, int * kd, float _Complex * ab, int * ldab, float * s, float * scond, float * amax, int * info) {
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

/* cpbequ: C alias for Fortran-convention cpbequ_ */
FBR_EXPORT void cpbequ(char * uplo, int * n, int * kd, float _Complex * ab, int * ldab, float * s, float * scond, float * amax, int * info) {
    cpbequ_(uplo, n, kd, ab, ldab, s, scond, amax, info);
}
