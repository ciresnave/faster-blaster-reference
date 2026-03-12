/* CPPEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cppequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cppequ_(char * uplo, int * n, float _Complex * ap, float * s, float * scond, float * amax, int * info) {
    (void)uplo;
    (void)n;
    (void)ap;
    (void)s;
    (void)scond;
    (void)amax;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cppequ: C alias for Fortran-convention cppequ_ */
FBR_EXPORT void cppequ(char * uplo, int * n, float _Complex * ap, float * s, float * scond, float * amax, int * info) {
    cppequ_(uplo, n, ap, s, scond, amax, info);
}
