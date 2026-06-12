#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* SLANGE - Single-precision general matrix norm */
float slange_ref(char norm, int m, int n, const float *a, int lda, float *work)
{
    int i, j;
    float scale, sum, max_val = 0.0f;

    (void)work;

    if (m <= 0 || n <= 0) {
        return 0.0f;
    }

    if (norm == 'M' || norm == 'm') {
        /* Maximum absolute value */
        for (j = 0; j < n; j++) {
            for (i = 0; i < m; i++) {
                float val = fabsf(a[i + j*lda]);
                if (val > max_val) max_val = val;
            }
        }
        return max_val;
    } else if (norm == 'F' || norm == 'f') {
        /* Frobenius norm */
        scale = 0.0f;
        sum = 1.0f;
        for (j = 0; j < n; j++) {
            for (i = 0; i < m; i++) {
                float val = fabsf(a[i + j*lda]);
                if (val == 0.0f) {
                    continue;
                }
                if (scale < val) {
                    sum = 1.0f + sum * (scale / val) * (scale / val);
                    scale = val;
                } else {
                    sum += (val / scale) * (val / scale);
                }
            }
        }
        if (scale == 0.0f) {
            return 0.0f;
        }
        return scale * sqrtf(sum);
    } else if (norm == 'I' || norm == 'i') {
        /* Infinity norm (row sum) */
        for (i = 0; i < m; i++) {
            sum = 0.0f;
            for (j = 0; j < n; j++) {
                sum += fabsf(a[i + j*lda]);
            }
            if (sum > max_val) max_val = sum;
        }
        return max_val;
    } else if (norm == 'O' || norm == 'o' || norm == '1') {
        /* One norm (column sum) */
        for (j = 0; j < n; j++) {
            sum = 0.0f;
            for (i = 0; i < m; i++) {
                sum += fabsf(a[i + j*lda]);
            }
            if (sum > max_val) max_val = sum;
        }
        return max_val;
    }
    return -1.0f;
}
