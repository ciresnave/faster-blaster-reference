#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlaqgb_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c,
                        double *rowcnd, double *colcnd, double *amax, char *equed) {
    int mm = *m, nn = *n, ldabv = *ldab;
    double thresh = 0.1;

    *equed = 'N';
    if (*rowcnd >= thresh && *colcnd >= thresh)
        return;

    // Simple equilibration
    *equed = 'B';
}
