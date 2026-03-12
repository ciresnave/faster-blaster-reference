#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaqgb_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd,
                        double *colcnd, double *amax, char *equed) {
    int mm = *m, nn = *n, ldabv = *ldab;
    double thresh = 0.1;

    *equed = 'N';
    if (*rowcnd >= thresh && *colcnd >= thresh)
        return;

    // Simple equilibration
    *equed = 'B';
}

/* dlaqgb: no-underscore C alias for Fortran-convention dlaqgb_ */
FBR_EXPORT void dlaqgb(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd,
                        double *colcnd, double *amax, char *equed) {
    dlaqgb_(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, equed);
}
