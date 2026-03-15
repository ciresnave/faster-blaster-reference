/**
 * @file clangt.c
 * @brief CLANGT - Return the value of the 1-norm, Frobenius norm, infinity-norm,
 *                 or the largest absolute value of a complex general tridiagonal matrix.
 *
 * norm='M': max(abs(a_ij))
 * norm='1' or 'O': 1-norm (max column sum)
 * norm='I': infinity-norm (max row sum)
 * norm='F' or 'E': Frobenius norm
 */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT float clangt_(char *norm, int *n, float _Complex *dl,
                         float _Complex *d, float _Complex *du) {
    int nn = *n;
    float value = 0.0f;
    char norm_type = *norm;

    if (nn <= 0) return value;

    if (norm_type == 'M' || norm_type == 'm') {
        /* Max absolute value of all elements */
        for (int i = 0; i < nn - 1; i++) {
            float temp = cabsf(dl[i]);
            if (temp > value) value = temp;
        }
        for (int i = 0; i < nn; i++) {
            float temp = cabsf(d[i]);
            if (temp > value) value = temp;
        }
        for (int i = 0; i < nn - 1; i++) {
            float temp = cabsf(du[i]);
            if (temp > value) value = temp;
        }
    } else if (norm_type == '1' || norm_type == 'O' || norm_type == 'o') {
        /* 1-norm: max column sum */
        if (nn == 1) {
            value = cabsf(d[0]);
        } else {
            /* First column: d[0] + dl[0] */
            value = cabsf(d[0]) + cabsf(dl[0]);
            /* Last column: du[n-2] + d[n-1] */
            float temp = cabsf(du[nn - 2]) + cabsf(d[nn - 1]);
            if (temp > value) value = temp;
            /* Interior columns: du[i-1] + d[i] + dl[i] */
            for (int i = 1; i < nn - 1; i++) {
                temp = cabsf(du[i - 1]) + cabsf(d[i]) + cabsf(dl[i]);
                if (temp > value) value = temp;
            }
        }
    } else if (norm_type == 'I' || norm_type == 'i') {
        /* Infinity-norm: max row sum */
        if (nn == 1) {
            value = cabsf(d[0]);
        } else {
            /* First row: d[0] + du[0] */
            value = cabsf(d[0]) + cabsf(du[0]);
            /* Last row: dl[n-2] + d[n-1] */
            float temp = cabsf(dl[nn - 2]) + cabsf(d[nn - 1]);
            if (temp > value) value = temp;
            /* Interior rows: dl[i-1] + d[i] + du[i] */
            for (int i = 1; i < nn - 1; i++) {
                temp = cabsf(dl[i - 1]) + cabsf(d[i]) + cabsf(du[i]);
                if (temp > value) value = temp;
            }
        }
    } else if (norm_type == 'F' || norm_type == 'f' ||
               norm_type == 'E' || norm_type == 'e') {
        /* Frobenius norm: sqrt(sum of squares of abs values) */
        float scale = 0.0f, sum = 1.0f;
        for (int i = 0; i < nn - 1; i++) {
            float absval = cabsf(dl[i]);
            if (absval > 0.0f) {
                if (scale < absval) {
                    sum = 1.0f + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                } else {
                    sum += (absval / scale) * (absval / scale);
                }
            }
        }
        for (int i = 0; i < nn; i++) {
            float absval = cabsf(d[i]);
            if (absval > 0.0f) {
                if (scale < absval) {
                    sum = 1.0f + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                } else {
                    sum += (absval / scale) * (absval / scale);
                }
            }
        }
        for (int i = 0; i < nn - 1; i++) {
            float absval = cabsf(du[i]);
            if (absval > 0.0f) {
                if (scale < absval) {
                    sum = 1.0f + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                } else {
                    sum += (absval / scale) * (absval / scale);
                }
            }
        }
        value = scale * sqrtf(sum);
    }

    return value;
}

