#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaev2_(double *a, double *b, double *c, double *rt1, double *rt2, double *cs1, double *sn1) {
    double sm = *a + *c;
    double df = *a - *c;
    double adf = fabsf(df);
    double tb = *b + *b;
    double ab = fabsf(tb);
    double rt = sqrtf(df * df + tb * tb);

    if (sm < 0.0) {
        *rt1 = 0.5 * (sm - rt);
        *rt2 = (*a / *rt1) * (*c) - (*b / *rt1) * (*b);
    } else if (sm > 0.0) {
        *rt1 = 0.5 * (sm + rt);
        *rt2 = (*a / *rt1) * (*c) - (*b / *rt1) * (*b);
    } else {
        *rt1 = 0.5 * rt;
        *rt2 = -0.5 * rt;
    }

    if (df >= 0.0) {
        *cs1 = df + rt;
        *sn1 = tb;
    } else {
        *cs1 = tb;
        *sn1 = -df + rt;
    }
}

/* dlaev2: no-underscore C alias for Fortran-convention dlaev2_ */
FBR_EXPORT void dlaev2(double *a, double *b, double *c, double *rt1, double *rt2, double *cs1, double *sn1) {
    dlaev2_(a, b, c, rt1, rt2, cs1, sn1);
}
