/* slarp - Givens rotation elimination */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slarp_(int *j, float *v, int *incv, float *x, int *incx,
                          float *c, float *s) {
    int count = *j;
    int step_v = *incv;
    int step_x = *incx;

    if (count <= 0)
        return;

    for (int index = 0; index < count; ++index) {
        int v_offset = index * step_v;
        int x_offset = index * step_x;
        float x_value = x[x_offset];
        float v_value = v[v_offset];

        x[x_offset] = *c * x_value + *s * v_value;
        v[v_offset] = -(*s) * x_value + *c * v_value;
    }
}
