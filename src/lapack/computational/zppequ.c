/* ZPPEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zppequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zppequ_(char * uplo, int * n, double _Complex * ap, double * s, double * scond, double * amax, int * info) {
    (void)uplo;
    (void)n;
    (void)ap;
    (void)s;
    (void)scond;
    (void)amax;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zppequ: C alias for Fortran-convention zppequ_ */
FBR_EXPORT void zppequ(char * uplo, int * n, double _Complex * ap, double * s, double * scond, double * amax, int * info) {
    zppequ_(uplo, n, ap, s, scond, amax, info);
}
