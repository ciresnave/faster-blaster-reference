#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slaev2_(float *a, float *b, float *c, float *rt1, float *rt2, float *cs1, float *sn1) {
    float sm = *a + *c;
    float df = *a - *c;
    float adf = fabsf(df);
    float tb = *b + *b;
    float ab = fabsf(tb);
    float rt;
    float v1;
    float v2;
    float norm;

    if (adf > ab) {
        float ratio = ab / adf;
        rt = adf * sqrtf(1.0F + (ratio * ratio));
    } else if (adf < ab) {
        float ratio = adf / ab;
        rt = ab * sqrtf(1.0F + (ratio * ratio));
    } else {
        rt = ab * sqrtf(2.0F);
    }

    *rt1 = 0.5F * (sm + rt);
    *rt2 = 0.5F * (sm - rt);

    v1 = *b;
    v2 = *rt1 - *a;

    if (v1 == 0.0F && v2 == 0.0F) {
        *cs1 = 1.0F;
        *sn1 = 0.0F;
        return;
    }

    norm = sqrtf((v1 * v1) + (v2 * v2));
    *cs1 = v1 / norm;
    *sn1 = v2 / norm;
}
