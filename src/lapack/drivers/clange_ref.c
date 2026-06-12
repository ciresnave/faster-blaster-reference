#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>


/* CLANGE - Complex single-precision general matrix norm */
float clange_ref(char norm, int m, int n, const float _Complex *a, int lda, float *work) {
    int i, j;
    float scale, sum, max_val = 0.0F;

    (void)work;

    if (m <= 0 || n <= 0) {
        return 0.0F;
    }

    if (norm == 'M' || norm == 'm') {
        for (j = 0; j < n; j++) {
            for (i = 0; i < m; i++) {
                float val = cabsf(a[i + j * lda]);
                if (val > max_val)
                    max_val = val;
            }
        }
        return max_val;
    } else if (norm == 'F' || norm == 'f') {
        scale = 0.0F;
        sum = 1.0F;
        for (j = 0; j < n; j++) {
            for (i = 0; i < m; i++) {
                float val = cabsf(a[i + j * lda]);
                if (val == 0.0F) {
                    continue;
                }
                if (scale < val) {
                    sum = 1.0F + sum * (scale / val) * (scale / val);
                    scale = val;
                } else {
                    sum += (val / scale) * (val / scale);
                }
            }
        }
        if (scale == 0.0F) {
            return 0.0F;
        }
        return scale * sqrtf(sum);
    } else if (norm == 'I' || norm == 'i') {
        for (i = 0; i < m; i++) {
            sum = 0.0F;
            for (j = 0; j < n; j++) {
                sum += cabsf(a[i + j * lda]);
            }
            if (sum > max_val)
                max_val = sum;
        }
        return max_val;
    } else if (norm == 'O' || norm == 'o' || norm == '1') {
        for (j = 0; j < n; j++) {
            sum = 0.0F;
            for (i = 0; i < m; i++) {
                sum += cabsf(a[i + j * lda]);
            }
            if (sum > max_val)
                max_val = sum;
        }
        return max_val;
    }
    return -1.0F;
}

