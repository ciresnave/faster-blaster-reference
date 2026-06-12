#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void slaqr1_(int *n, float *h, int *ldh, float *sr1, float *si1, float *sr2, float *si2,
                                   float *v) {
    int ldh_val = *ldh;
    float s;
    float h21s;

    v[0] = 0.0f;
    v[1] = 0.0f;
    v[2] = 0.0f;
    if ((*n != 2 && *n != 3) || ldh_val < *n) {
        return;
    }

    if (*n == 2) {
        float h11 = h[0];
        float h21 = h[1];
        float h12 = h[ldh_val];
        float h22 = h[ldh_val + 1];

        s = fabsf(h11 - *sr2) + fabsf(*si2) + fabsf(h21);
        if (s == 0.0f) {
            return;
        }

        h21s = h21 / s;
        v[0] = h21s * h12 + (h11 - *sr1) * ((h11 - *sr2) / s) - *si1 * (*si2 / s);
        v[1] = h21s * (h11 + h22 - *sr1 - *sr2);
        return;
    }

    {
        float h11 = h[0];
        float h21 = h[1];
        float h31 = h[2];
        float h12 = h[ldh_val];
        float h22 = h[ldh_val + 1];
        float h32 = h[ldh_val + 2];
        float h13 = h[2 * ldh_val];
        float h23 = h[2 * ldh_val + 1];
        float h33 = h[2 * ldh_val + 2];
        float h31s;

        s = fabsf(h11 - *sr2) + fabsf(*si2) + fabsf(h21) + fabsf(h31);
        if (s == 0.0f) {
            return;
        }

        h21s = h21 / s;
        h31s = h31 / s;
        v[0] = (h11 - *sr1) * ((h11 - *sr2) / s) - *si1 * (*si2 / s) + h12 * h21s + h13 * h31s;
        v[1] = h21s * (h11 + h22 - *sr1 - *sr2) + h32 * h31s;
        v[2] = h31s * (h11 + h33 - *sr1 - *sr2) + h23 * h21s;
    }
}
