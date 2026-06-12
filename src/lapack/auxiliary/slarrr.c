/* slarrr - Test whether relative-accuracy preserving eigenvalue work is warranted */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void slarrr_(int *n, float *d, float *e, int *info) {
    const int n_value = *n;
    const float relcond = 0.999F;
    float offdig = 0.0F;
    float tmp;

    if (n_value <= 0) {
        *info = 0;
        return;
    }

    *info = 1;
    e[n_value - 1] = 0.0F;

    tmp = sqrtf(fabsf(d[0]));
    if (tmp < sqrtf(FLT_MIN / FLT_EPSILON)) {
        return;
    }

    for (int index = 1; index < n_value; ++index) {
        const float tmp2 = sqrtf(fabsf(d[index]));
        const float offdig2 = fabsf(e[index - 1]) / (tmp * tmp2);

        if (tmp2 < sqrtf(FLT_MIN / FLT_EPSILON)) {
            return;
        }
        if (offdig + offdig2 >= relcond) {
            return;
        }
        tmp = tmp2;
        offdig = offdig2;
    }

    *info = 0;
}
