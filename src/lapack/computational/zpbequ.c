/* ZPBEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zpbequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zpbequ_(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, double * s, double * scond, double * amax, int * info) {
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

/* zpbequ: C alias for Fortran-convention zpbequ_ */
FBR_EXPORT void zpbequ(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, double * s, double * scond, double * amax, int * info) {
    zpbequ_(uplo, n, kd, ab, ldab, s, scond, amax, info);
}
