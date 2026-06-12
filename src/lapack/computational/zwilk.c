/* zwilk - Compute Wilkinson shift for complex double precision matrix. */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zwilk_(char *side, char *uvs, int *m, int *n, double _Complex *c, double _Complex *v,
                                     double _Complex *pivot, int *info) {
    double _Complex a11;
    double _Complex a12;
    double _Complex a21;
    double _Complex a22;
    double _Complex trace;
    double _Complex det;
    double _Complex disc;
    double _Complex sqrt_disc;
    double _Complex lambda1;
    double _Complex lambda2;
    double dist1;
    double dist2;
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
    disc = (trace * trace) - (4.0 * det);
    sqrt_disc = csqrt(disc);
    lambda1 = 0.5 * (trace + sqrt_disc);
    lambda2 = 0.5 * (trace - sqrt_disc);
    dist1 = cabs(lambda1 - a22);
    dist2 = cabs(lambda2 - a22);

    if (pivot != NULL) {
        pivot[0] = (dist1 < dist2) ? lambda1 : lambda2;
    }
}
