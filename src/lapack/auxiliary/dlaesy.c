#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaesy_(double *a, double *b, double *c, double *rt1, double *rt2, double *evscal, double *cs1,
                        double *sn1) {
    double sm = *a + *c;
    double df = *a - *c;
    double adf = fabsf(df);
    double tb = *b + *b;
    double ab = fabsf(tb);

    *rt1 = 0.5 * sm;
    *rt2 = 0.5 * sm;
    *evscal = 1.0;
    *cs1 = 1.0;
    *sn1 = 0.0;
}


