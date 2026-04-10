/* slaed5 - Solve the 2x2 secular equation */
#include <blas_reference.h>

#include <math.h>

LAPACK_KERNEL FBR_EXPORT void slaed5_(int *i, float *d, float *z, float *delta, float *rho, float *dlam) {
    const int index = *i;
    const float del = d[1] - d[0];
    const float z1_sq = z[0] * z[0];
    const float z2_sq = z[1] * z[1];

    if (index < 1 || index > 2) {
        *dlam = 0.0F;
        delta[0] = 0.0F;
        delta[1] = 0.0F;
        return;
    }

    if (index == 1) {
        float w = 1.0F + ((2.0F * (*rho) * (z2_sq - z1_sq)) / del);
        if (w > 0.0F) {
            float b = del + ((*rho) * (z1_sq + z2_sq));
            float c = (*rho) * z1_sq * del;
            float tau = (2.0F * c) / (b + sqrtf(fabsf((b * b) - (4.0F * c))));
            *dlam = d[0] + tau;
            delta[0] = -z[0] / tau;
            delta[1] = z[1] / (del - tau);
        } else {
            float b = -del + ((*rho) * (z1_sq + z2_sq));
            float c = (*rho) * z2_sq * del;
            float tau = (b > 0.0F) ? ((-2.0F * c) / (b + sqrtf((b * b) + (4.0F * c))))
                                   : ((b - sqrtf((b * b) + (4.0F * c))) / 2.0F);
            *dlam = d[1] + tau;
            delta[0] = -z[0] / (del + tau);
            delta[1] = -z[1] / tau;
        }
    } else {
        float b = -del + ((*rho) * (z1_sq + z2_sq));
        float c = (*rho) * z2_sq * del;
        float tau =
            (b > 0.0F) ? ((b + sqrtf((b * b) + (4.0F * c))) / 2.0F) : ((2.0F * c) / (-b + sqrtf((b * b) + (4.0F * c))));
        *dlam = d[1] + tau;
        delta[0] = -z[0] / (del + tau);
        delta[1] = -z[1] / tau;
    }

    float norm = sqrtf((delta[0] * delta[0]) + (delta[1] * delta[1]));
    delta[0] /= norm;
    delta[1] /= norm;
}
