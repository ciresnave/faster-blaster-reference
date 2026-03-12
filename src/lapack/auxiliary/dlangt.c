/**
 * dlangt - Return norm of tridiagonal matrix (double precision)
 */

#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

FBR_EXPORT double dlangt_(char *norm, int *n, double *dl, double *d, double *du) {
    int nn = *n;
    double value = 0.0;
    char norm_type = *norm;
    
    if (nn <= 0) return value;
    
    if (norm_type == 'M' || norm_type == 'm') {
        /* Max absolute value */
        for (int i = 0; i < nn - 1; i++) {
            double temp = fabs(dl[i]);
            if (temp > value) value = temp;
        }
        for (int i = 0; i < nn; i++) {
            double temp = fabs(d[i]);
            if (temp > value) value = temp;
        }
        for (int i = 0; i < nn - 1; i++) {
            double temp = fabs(du[i]);
            if (temp > value) value = temp;
        }
    } else if (norm_type == '1' || norm_type == 'O' || norm_type == 'o') {
        /* One norm */
        if (nn == 1) {
            value = fabs(d[0]);
        } else {
            value = fabs(d[0]) + fabs(du[0]);
            double temp = fabs(d[nn - 1]) + fabs(dl[nn - 2]);
            if (temp > value) value = temp;
            for (int i = 1; i < nn - 1; i++) {
                temp = fabs(d[i]) + fabs(dl[i - 1]) + fabs(du[i]);
                if (temp > value) value = temp;
            }
        }
    } else if (norm_type == 'I' || norm_type == 'i') {
        /* Infinity norm (same as one norm for symmetric tridiagonal) */
        if (nn == 1) {
            value = fabs(d[0]);
        } else {
            value = fabs(d[0]) + fabs(du[0]);
            double temp = fabs(d[nn - 1]) + fabs(dl[nn - 2]);
            if (temp > value) value = temp;
            for (int i = 1; i < nn - 1; i++) {
                temp = fabs(d[i]) + fabs(dl[i - 1]) + fabs(du[i]);
                if (temp > value) value = temp;
            }
        }
    } else if (norm_type == 'F' || norm_type == 'f' || norm_type == 'E' || norm_type == 'e') {
        /* Frobenius norm */
        double scale = 0.0, sum = 1.0;
        for (int i = 0; i < nn - 1; i++) {
            double absval = fabs(dl[i]);
            if (absval > 0.0) {
                if (scale < absval) {
                    sum = 1.0 + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                } else {
                    sum += (absval / scale) * (absval / scale);
                }
            }
        }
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
            double absval = fabs(du[i]);
            if (absval > 0.0) {
                if (scale < absval) {
                    sum = 1.0 + sum * (scale / absval) * (scale / absval);
                    scale = absval;
                } else {
                    sum += (absval / scale) * (absval / scale);
                }
            }
        }
        value = scale * sqrt(sum);
    }
    
    return value;
}
