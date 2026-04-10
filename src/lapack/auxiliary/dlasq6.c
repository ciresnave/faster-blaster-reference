#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT int dlasq6_(int *i0, int *n0, double *z, int *pp) {
    int active_count = *n0 - *i0 + 1;
    double min_value;

    (void)pp;

    if (active_count <= 0) {
        return 0;
    }

    min_value = z[0];
    if (min_value < 0.0) {
        min_value = -min_value;
    }
    for (int index = 0; index < active_count; ++index) {
        double value = z[index];

        if (value < 0.0) {
            value = -value;
        }
        z[index] = value;
        if (value < min_value) {
            min_value = value;
        }
    }

    z[0] = min_value;
    return active_count;
}
