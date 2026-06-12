#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>


/* ZLANGE - Complex double-precision general matrix norm */
double zlange_ref(char norm, int m, int n, const double _Complex *a, int lda, double *work) {
    int i, j;
    double scale, sum, max_val = 0.0;

    (void)work;

    if (m <= 0 || n <= 0) {
        return 0.0;
    }

    if (norm == 'M' || norm == 'm') {
        for (j = 0; j < n; j++) {
            for (i = 0; i < m; i++) {
                double val = cabs(a[i + j * lda]);
                if (val > max_val)
                    max_val = val;
            }
        }
        return max_val;
    } else if (norm == 'F' || norm == 'f') {
        scale = 0.0;
        sum = 1.0;
        for (j = 0; j < n; j++) {
            for (i = 0; i < m; i++) {
                double val = cabs(a[i + j * lda]);
                if (val == 0.0) {
                    continue;
                }
                if (scale < val) {
                    sum = 1.0 + sum * (scale / val) * (scale / val);
                    scale = val;
                } else {
                    sum += (val / scale) * (val / scale);
                }
            }
        }
        if (scale == 0.0) {
            return 0.0;
        }
        return scale * sqrt(sum);
    } else if (norm == 'I' || norm == 'i') {
        for (i = 0; i < m; i++) {
            sum = 0.0;
            for (j = 0; j < n; j++) {
                sum += cabs(a[i + j * lda]);
            }
            if (sum > max_val)
                max_val = sum;
        }
        return max_val;
    } else if (norm == 'O' || norm == 'o' || norm == '1') {
        for (j = 0; j < n; j++) {
            sum = 0.0;
            for (i = 0; i < m; i++) {
                sum += cabs(a[i + j * lda]);
            }
            if (sum > max_val)
                max_val = sum;
        }
        return max_val;
    }
    return -1.0;
}

