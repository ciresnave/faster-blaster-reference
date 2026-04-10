/* dlaed5 - Solve the 2x2 secular equation */
#include <blas_reference.h>

#include <math.h>

LAPACK_KERNEL FBR_EXPORT void dlaed5_(int *i, double *d, double *z, double *delta, double *rho, double *dlam) {
    const int index = *i;
    const double del = d[1] - d[0];
    const double z1_sq = z[0] * z[0];
    const double z2_sq = z[1] * z[1];

    if (index < 1 || index > 2) {
        *dlam = 0.0;
        delta[0] = 0.0;
        delta[1] = 0.0;
        return;
    }

    if (index == 1) {
        double w = 1.0 + ((2.0 * (*rho) * (z2_sq - z1_sq)) / del);
        if (w > 0.0) {
            double b = del + ((*rho) * (z1_sq + z2_sq));
            double c = (*rho) * z1_sq * del;
            double tau = (2.0 * c) / (b + sqrt(fabs((b * b) - (4.0 * c))));
            *dlam = d[0] + tau;
            delta[0] = -z[0] / tau;
            delta[1] = z[1] / (del - tau);
        } else {
            double b = -del + ((*rho) * (z1_sq + z2_sq));
            double c = (*rho) * z2_sq * del;
            double tau =
                (b > 0.0) ? ((-2.0 * c) / (b + sqrt((b * b) + (4.0 * c)))) : ((b - sqrt((b * b) + (4.0 * c))) / 2.0);
            *dlam = d[1] + tau;
            delta[0] = -z[0] / (del + tau);
            delta[1] = -z[1] / tau;
        }
    } else {
        double b = -del + ((*rho) * (z1_sq + z2_sq));
        double c = (*rho) * z2_sq * del;
        double tau =
            (b > 0.0) ? ((b + sqrt((b * b) + (4.0 * c))) / 2.0) : ((2.0 * c) / (-b + sqrt((b * b) + (4.0 * c))));
        *dlam = d[1] + tau;
        delta[0] = -z[0] / (del + tau);
        delta[1] = -z[1] / tau;
    }

    double norm = sqrt((delta[0] * delta[0]) + (delta[1] * delta[1]));
    delta[0] /= norm;
    delta[1] /= norm;
}
