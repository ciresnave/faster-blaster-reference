/* CPOEQU: LAPACK Computational Routine */
#include <stddef.h>
#include <complex.h>
#include <fbr_export.h>

/* cpoequ_: Fortran-convention LAPACK stub (not yet implemented) */
FBR_EXPORT void cpoequ_(int * n, float _Complex * a, int * lda, float * s, float * scond, float * amax, int * info) {
    (void)n;
    (void)a;
    (void)lda;
    (void)s;
    (void)scond;
    (void)amax;
    (void)info;
    if (info) *info = -999; /* Not yet implemented */
}

/* cpoequ: C alias for Fortran-convention cpoequ_ */
FBR_EXPORT void cpoequ(int * n, float _Complex * a, int * lda, float * s, float * scond, float * amax, int * info) {
    cpoequ_(n, a, lda, s, scond, amax, info);
}
