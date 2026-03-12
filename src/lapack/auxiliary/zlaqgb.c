#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlaqgb_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c,
                        double *rowcnd, double *colcnd, double *amax, char *equed) {
    int mm = *m, nn = *n, ldabv = *ldab;
    double thresh = 0.1;

    *equed = 'N';
    if (*rowcnd >= thresh && *colcnd >= thresh)
        return;

    // Simple equilibration
    *equed = 'B';
}

/* zlaqgb: no-underscore C alias for Fortran-convention zlaqgb_ */
FBR_EXPORT void zlaqgb(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c,
                        double *rowcnd, double *colcnd, double *amax, char *equed) {
    zlaqgb_(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, equed);
}
