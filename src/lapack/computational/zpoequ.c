/* ZPOEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* zpoequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void zpoequ_(int * n, double _Complex * a, int * lda, double * s, double * scond, double * amax, int * info) {
    (void)n;
    (void)a;
    (void)lda;
    (void)s;
    (void)scond;
    (void)amax;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* zpoequ: C alias for Fortran-convention zpoequ_ */
FBR_EXPORT void zpoequ(int * n, double _Complex * a, int * lda, double * s, double * scond, double * amax, int * info) {
    zpoequ_(n, a, lda, s, scond, amax, info);
}
