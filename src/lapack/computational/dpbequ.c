/* DPBEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dpbequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dpbequ_(char * uplo, int * n, int * kd, double * ab, int * ldab, double * s, double * scond, double * amax, int * info) {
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

/* dpbequ: C alias for Fortran-convention dpbequ_ */
FBR_EXPORT void dpbequ(char * uplo, int * n, int * kd, double * ab, int * ldab, double * s, double * scond, double * amax, int * info) {
    dpbequ_(uplo, n, kd, ab, ldab, s, scond, amax, info);
}
