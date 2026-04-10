/**
 * dlanst - Return norm of symmetric tridiagonal matrix (double precision)
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

FBR_EXPORT double dlanst_(char *norm, int *n, double *d, double *e) {
    int nn = *n;
    double value = 0.0;
    char norm_type = *norm;
    
    if (nn <= 0) return value;
    
    if (norm_type == 'M' || norm_type == 'm') {
        /* Max absolute value */
        for (int i = 0; i < nn; i++) {
            double temp = fabs(d[i]);
            if (temp > value) value = temp;
        }
        for (int i = 0; i < nn - 1; i++) {
            double temp = fabs(e[i]);
            if (temp > value) value = temp;
        }
    } else if (norm_type == '1' || norm_type == 'O' || norm_type == 'o' || norm_type == 'I' || norm_type == 'i') {
        /* One/Infinity norm */
        if (nn == 1) {
            value = fabs(d[0]);
        } else {
            value = fabs(d[0]) + fabs(e[0]);
            double temp = fabs(d[nn - 1]) + fabs(e[nn - 2]);
            if (temp > value) value = temp;
            for (int i = 1; i < nn - 1; i++) {
                temp = fabs(d[i]) + fabs(e[i - 1]) + fabs(e[i]);
                if (temp > value) value = temp;
            }
        }
    } else if (norm_type == 'F' || norm_type == 'f' || norm_type == 'E' || norm_type == 'e') {
        /* Frobenius norm */
        double scale = 0.0, sum = 1.0;
        for (int i = 0; i < nn; i++) {
            double absval = fabs(d[i]);
            if (absval > 0.0) {
                if (scale < absval) {
                    sum = 1.0 + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                } else {
                    sum += (absval / scale) * (absval / scale);
                }
            }
        }
        for (int i = 0; i < nn - 1; i++) {
            double absval = fabs(e[i]);
            if (absval > 0.0) {
                if (scale < absval) {
                    sum = 2.0 + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                } else {
                    sum += 2.0 * (absval / scale) * (absval / scale);
                }
            }
        }
        value = scale * sqrt(sum);
    }
    
    return value;
}
