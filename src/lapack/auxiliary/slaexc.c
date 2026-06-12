#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void slaexc_(int *wantq, int *n, float *t, int *ldt, float *q, int *ldq, int *j1, int *n1,
                                   int *n2, float *work, int *info) {
    (void)work;
    if (!info) {
        return;
    }
    *info = 0;
    if (!n || !t || !ldt || !j1 || !n1 || !n2) {
        return;
    }
    if (*n1 == 0 || *n2 == 0 || *n == 0) {
        return;
    }

    int j = *j1 - 1;
    int j2 = j + 1;
    int nn = *n;
    int ldt_val = *ldt;
    int ldq_val = ldq ? *ldq : 0;

    if (*n1 != 1 || *n2 != 1 || j < 0 || j2 >= nn) {
        return;
    }

    float t11 = t[j + (j * ldt_val)];
    float t12 = t[j + (j2 * ldt_val)];
    float t22 = t[j2 + (j2 * ldt_val)];
    float delta = t22 - t11;
    float abs_t12 = fabsf(t12);
    float abs_delta = fabsf(delta);

    if (abs_t12 == 0.0F && abs_delta == 0.0F) {
        return;
    }

    if (abs_t12 == 0.0F) {
        t[j + (j * ldt_val)] = t22;
        t[j2 + (j2 * ldt_val)] = t11;
        return;
    }

    float norm = sqrtf((abs_t12 * abs_t12) + (abs_delta * abs_delta));
    if (norm == 0.0F) {
        *info = 1;
        return;
    }

    float c = abs_t12 / norm;
    float s = (delta * t12) / (abs_t12 * norm);

    for (int i = 0; i <= j2; i++) {
        float tij = t[i + (j * ldt_val)];
        float tij2 = t[i + (j2 * ldt_val)];
        t[i + (j * ldt_val)] = (c * tij) + (s * tij2);
        t[i + (j2 * ldt_val)] = (-s * tij) + (c * tij2);
    }

    for (int k = j; k < nn; k++) {
        float tjk = t[j + (k * ldt_val)];
        float tj2k = t[j2 + (k * ldt_val)];
        t[j + (k * ldt_val)] = (c * tjk) + (s * tj2k);
        t[j2 + (k * ldt_val)] = (-s * tjk) + (c * tj2k);
    }

    t[j2 + (j * ldt_val)] = 0.0F;

    if (wantq && *wantq && q && ldq && ldq_val > 0) {
        for (int i = 0; i < nn; i++) {
            float qij = q[i + (j * ldq_val)];
            float qij2 = q[i + (j2 * ldq_val)];
            q[i + (j * ldq_val)] = (c * qij) - (s * qij2);
            q[i + (j2 * ldq_val)] = (s * qij) + (c * qij2);
        }
    }
}
