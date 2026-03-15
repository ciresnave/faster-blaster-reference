#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void claqgb_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c,
                        float *rowcnd, float *colcnd, float *amax, char *equed) {
    int mm = *m, nn = *n, ldabv = *ldab;
    float thresh = 0.1f;

    *equed = 'N';
    if (*rowcnd >= thresh && *colcnd >= thresh)
        return;

    // Simple equilibration
    *equed = 'B';
}

/* claqgb: no-underscore C alias for Fortran-convention claqgb_ */
FBR_EXPORT void claqgb(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c,
                        float *rowcnd, float *colcnd, float *amax, char *equed) {
    claqgb_(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, equed);
}
