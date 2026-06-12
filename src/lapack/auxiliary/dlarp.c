/* dlarp - Double precision Givens rotation */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlarp_(int *j, double *v, int *incv, double *x, int *incx,
                          double *c, double *s) {
    int count = *j;
    int step_v = *incv;
    int step_x = *incx;

    if (count <= 0)
        return;

    for (int index = 0; index < count; ++index) {
        int v_offset = index * step_v;
        int x_offset = index * step_x;
        double x_value = x[x_offset];
        double v_value = v[v_offset];

        x[x_offset] = *c * x_value + *s * v_value;
        v[v_offset] = -(*s) * x_value + *c * v_value;
    }
}
