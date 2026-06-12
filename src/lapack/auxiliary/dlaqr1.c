#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void dlaqr1_(int *n, double *h, int *ldh, double *sr1, double *si1, double *sr2, double *si2,
                                   double *v) {
    int ldh_val = *ldh;
    double s;
    double h21s;

    v[0] = 0.0;
    v[1] = 0.0;
    v[2] = 0.0;
    if ((*n != 2 && *n != 3) || ldh_val < *n) {
        return;
    }

    if (*n == 2) {
        double h11 = h[0];
        double h21 = h[1];
        double h12 = h[ldh_val];
        double h22 = h[ldh_val + 1];

        s = fabs(h11 - *sr2) + fabs(*si2) + fabs(h21);
        if (s == 0.0) {
            return;
        }

        h21s = h21 / s;
        v[0] = h21s * h12 + (h11 - *sr1) * ((h11 - *sr2) / s) - *si1 * (*si2 / s);
        v[1] = h21s * (h11 + h22 - *sr1 - *sr2);
        return;
    }

    {
        double h11 = h[0];
        double h21 = h[1];
        double h31 = h[2];
        double h12 = h[ldh_val];
        double h22 = h[ldh_val + 1];
        double h32 = h[ldh_val + 2];
        double h13 = h[2 * ldh_val];
        double h23 = h[2 * ldh_val + 1];
        double h33 = h[2 * ldh_val + 2];
        double h31s;

        s = fabs(h11 - *sr2) + fabs(*si2) + fabs(h21) + fabs(h31);
        if (s == 0.0) {
            return;
        }

        h21s = h21 / s;
        h31s = h31 / s;
        v[0] = (h11 - *sr1) * ((h11 - *sr2) / s) - *si1 * (*si2 / s) + h12 * h21s + h13 * h31s;
        v[1] = h21s * (h11 + h22 - *sr1 - *sr2) + h32 * h31s;
        v[2] = h31s * (h11 + h33 - *sr1 - *sr2) + h23 * h21s;
    }
}
