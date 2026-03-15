/**
 * slangt - Return norm of tridiagonal matrix (single precision)
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

FBR_EXPORT float slangt_(char *norm, int *n, float *dl, float *d, float *du) {
    int nn = *n;
    float value = 0.0f;
    char norm_type = *norm;
    
    if (nn <= 0) return value;
    
    if (norm_type == 'M' || norm_type == 'm') {
        /* Max absolute value */
        for (int i = 0; i < nn - 1; i++) {
            float temp = fabsf(dl[i]);
            if (temp > value) value = temp;
        }
        for (int i = 0; i < nn; i++) {
            float temp = fabsf(d[i]);
            if (temp > value) value = temp;
        }
        for (int i = 0; i < nn - 1; i++) {
            float temp = fabsf(du[i]);
            if (temp > value) value = temp;
        }
    } else if (norm_type == '1' || norm_type == 'O' || norm_type == 'o') {
        /* One norm */
        if (nn == 1) {
            value = fabsf(d[0]);
        } else {
            value = fabsf(d[0]) + fabsf(du[0]);
            float temp = fabsf(d[nn - 1]) + fabsf(dl[nn - 2]);
            if (temp > value) value = temp;
            for (int i = 1; i < nn - 1; i++) {
                temp = fabsf(d[i]) + fabsf(dl[i - 1]) + fabsf(du[i]);
                if (temp > value) value = temp;
            }
        }
    } else if (norm_type == 'I' || norm_type == 'i') {
        /* Infinity norm (same as one norm for symmetric tridiagonal) */
        if (nn == 1) {
            value = fabsf(d[0]);
        } else {
            value = fabsf(d[0]) + fabsf(du[0]);
            float temp = fabsf(d[nn - 1]) + fabsf(dl[nn - 2]);
            if (temp > value) value = temp;
            for (int i = 1; i < nn - 1; i++) {
                temp = fabsf(d[i]) + fabsf(dl[i - 1]) + fabsf(du[i]);
                if (temp > value) value = temp;
            }
        }
    } else if (norm_type == 'F' || norm_type == 'f' || norm_type == 'E' || norm_type == 'e') {
        /* Frobenius norm */
        float scale = 0.0f, sum = 1.0f;
        for (int i = 0; i < nn - 1; i++) {
            float absval = fabsf(dl[i]);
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
            float absval = fabsf(d[i]);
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
            float absval = fabsf(du[i]);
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
