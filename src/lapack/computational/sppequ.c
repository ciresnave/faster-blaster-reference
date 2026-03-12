/* SPPEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* sppequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void sppequ_(char * uplo, int * n, float * ap, float * s, float * scond, float * amax, int * info) {
    (void)uplo;
    (void)n;
    (void)ap;
    (void)s;
    (void)scond;
    (void)amax;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* sppequ: C alias for Fortran-convention sppequ_ */
FBR_EXPORT void sppequ(char * uplo, int * n, float * ap, float * s, float * scond, float * amax, int * info) {
    sppequ_(uplo, n, ap, s, scond, amax, info);
}
