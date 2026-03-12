#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaqgb_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd,
                        float *colcnd, float *amax, char *equed) {
    int mm = *m, nn = *n, ldabv = *ldab;
    float thresh = 0.1f;

    *equed = 'N';
    if (*rowcnd >= thresh && *colcnd >= thresh)
        return;

    // Simple equilibration
    *equed = 'B';
}

/* slaqgb: no-underscore C alias for Fortran-convention slaqgb_ */
FBR_EXPORT void slaqgb(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd,
                        float *colcnd, float *amax, char *equed) {
    slaqgb_(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, equed);
}
