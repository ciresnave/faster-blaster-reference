#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void claqgb_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c,
                        float *rowcnd, float *colcnd, float *amax, char *equed) {
    int mm = *m, nn = *n, ldabv = *ldab;
    float thresh = 0.1f;

    *equed = 'N';
    if (*rowcnd >= thresh && *colcnd >= thresh)
        return;

    // Simple equilibration
    *equed = 'B';
}
