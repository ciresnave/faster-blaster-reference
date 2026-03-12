/* DPPEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>

/* dppequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void dppequ_(char * uplo, int * n, double * ap, double * s, double * scond, double * amax, int * info) {
    (void)uplo;
    (void)n;
    (void)ap;
    (void)s;
    (void)scond;
    (void)amax;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* dppequ: C alias for Fortran-convention dppequ_ */
FBR_EXPORT void dppequ(char * uplo, int * n, double * ap, double * s, double * scond, double * amax, int * info) {
    dppequ_(uplo, n, ap, s, scond, amax, info);
}
