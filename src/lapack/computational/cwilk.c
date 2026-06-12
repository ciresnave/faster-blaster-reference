/* cwilk - Compute Wilkinson shift for complex single precision matrix. */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cwilk_(char *side, char *uvs, int *m, int *n, float _Complex *c, float _Complex *v,
                                     float _Complex *pivot, int *info) {
    float _Complex a11;
    float _Complex a12;
    float _Complex a21;
    float _Complex a22;
    float _Complex trace;
    float _Complex det;
    float _Complex disc;
    float _Complex sqrt_disc;
    float _Complex lambda1;
    float _Complex lambda2;
    float dist1;
    float dist2;
    int last_row;
    int prev_row;

    (void)uvs;
    (void)v;

    *info = 0;

    if (*side != 'L' && *side != 'R') {
        *info = -1;
        return;
    }
    if (*m < 2) {
        *info = -3;
        return;
    }
    if (*n < 1) {
        *info = -4;
        return;
    }

    last_row = *m - 1;
    prev_row = *m - 2;

    a11 = c[prev_row + (prev_row * (*m))];
    a12 = c[prev_row + (last_row * (*m))];
    a21 = c[last_row + (prev_row * (*m))];
    a22 = c[last_row + (last_row * (*m))];

    trace = a11 + a22;
    det = (a11 * a22) - (a12 * a21);
    disc = (trace * trace) - (4.0F * det);
    sqrt_disc = csqrtf(disc);
    lambda1 = 0.5F * (trace + sqrt_disc);
    lambda2 = 0.5F * (trace - sqrt_disc);
    dist1 = cabsf(lambda1 - a22);
    dist2 = cabsf(lambda2 - a22);

    if (pivot != NULL) {
        pivot[0] = (dist1 < dist2) ? lambda1 : lambda2;
    }
}
