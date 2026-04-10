/**
 * slanst - Return norm of symmetric tridiagonal matrix (single precision)
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

FBR_EXPORT float slanst_(char *norm, int *n, float *d, float *e) {
    int nn = *n;
    float value = 0.0f;
    char norm_type = *norm;
    
    if (nn <= 0) return value;
    
    if (norm_type == 'M' || norm_type == 'm') {
        /* Max absolute value */
        for (int i = 0; i < nn; i++) {
            float temp = fabsf(d[i]);
            if (temp > value) value = temp;
        }
        for (int i = 0; i < nn - 1; i++) {
            float temp = fabsf(e[i]);
            if (temp > value) value = temp;
        }
    } else if (norm_type == '1' || norm_type == 'O' || norm_type == 'o' || norm_type == 'I' || norm_type == 'i') {
        /* One/Infinity norm */
        if (nn == 1) {
            value = fabsf(d[0]);
        } else {
            value = fabsf(d[0]) + fabsf(e[0]);
            float temp = fabsf(d[nn - 1]) + fabsf(e[nn - 2]);
            if (temp > value) value = temp;
            for (int i = 1; i < nn - 1; i++) {
                temp = fabsf(d[i]) + fabsf(e[i - 1]) + fabsf(e[i]);
                if (temp > value) value = temp;
            }
        }
    } else if (norm_type == 'F' || norm_type == 'f' || norm_type == 'E' || norm_type == 'e') {
        /* Frobenius norm */
        float scale = 0.0f, sum = 1.0f;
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
            float absval = fabsf(e[i]);
            if (absval > 0.0f) {
                if (scale < absval) {
                    sum = 2.0f + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                } else {
                    sum += 2.0f * (absval / scale) * (absval / scale);
                }
            }
        }
        value = scale * sqrtf(sum);
    }
    
    return value;
}
