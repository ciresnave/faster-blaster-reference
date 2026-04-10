#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlaev2_(double *a, double *b, double *c, double *rt1, double *rt2, double *cs1,
                                   double *sn1) {
    double sm = *a + *c;
    double df = *a - *c;
    double adf = fabs(df);
    double tb = *b + *b;
    double ab = fabs(tb);
    double rt;
    double v1;
    double v2;
    double norm;

    if (adf > ab) {
        double ratio = ab / adf;
        rt = adf * sqrt(1.0 + (ratio * ratio));
    } else if (adf < ab) {
        double ratio = adf / ab;
        rt = ab * sqrt(1.0 + (ratio * ratio));
    } else {
        rt = ab * sqrt(2.0);
    }

    *rt1 = 0.5 * (sm + rt);
    *rt2 = 0.5 * (sm - rt);

    v1 = *b;
    v2 = *rt1 - *a;

    if (v1 == 0.0 && v2 == 0.0) {
        *cs1 = 1.0;
        *sn1 = 0.0;
        return;
    }

    norm = sqrt((v1 * v1) + (v2 * v2));
    *cs1 = v1 / norm;
    *sn1 = v2 / norm;
}
