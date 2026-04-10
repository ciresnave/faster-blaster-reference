#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <math.h>

static char fb_ascii_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - ('a' - 'A'));
    }

    return value;
}
/**
 * SLANTR - Compute norm of a triangular matrix (single precision)
 * norm: 'M'=max-abs, 'I'=infinity-norm, '1'=one-norm, 'F'=Frobenius
 * uplo: 'U'=upper, 'L'=lower; diag: 'U'=unit, 'N'=non-unit
 */
FBR_EXPORT float slantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const float *a,
              const int *lda, float *work) {
    int i, j;
    int upper;
    int diag_is_unit;
    int diag_count;
    char norm_type;
    float result;
    float sum;

    (void)work;

    if (*m == 0 || *n == 0)
        return 0.0f;

    upper = (fb_ascii_upper(uplo[0]) == 'U');
    diag_is_unit = (fb_ascii_upper(diag[0]) == 'U');
    diag_count = (*m < *n) ? *m : *n;
    norm_type = fb_ascii_upper(norm[0]);
    result = 0.0f;

    if (norm_type == 'M') {
        result = diag_is_unit ? 1.0f : 0.0f;
        for (j = 0; j < *n; ++j) {
            int row_start = upper ? 0 : j;
            int row_end = upper ? ((*m - 1 < j) ? *m - 1 : j) : *m - 1;
            if (row_start > row_end)
                continue;
            for (i = row_start; i <= row_end; ++i) {
                float value;
                if (diag_is_unit && i == j)
                    continue;
                value = fabsf(a[i + (j * *lda)]);
                if (value > result)
                    result = value;
            }
        }
        return result;
    }

    if (norm_type == '1' || norm_type == 'O') {
        for (j = 0; j < *n; ++j) {
            int row_start = upper ? 0 : j;
            int row_end = upper ? ((*m - 1 < j) ? *m - 1 : j) : *m - 1;
            sum = 0.0f;
            if (row_start > row_end) {
                continue;
            }
            for (i = row_start; i <= row_end; ++i) {
                if (diag_is_unit && i == j)
                    sum += 1.0f;
                else
                    sum += fabsf(a[i + (j * *lda)]);
            }
            if (sum > result)
                result = sum;
        }
        return result;
    }

    if (norm_type == 'I') {
        for (i = 0; i < *m; ++i) {
            int col_start = upper ? i : 0;
            int col_end = upper ? *n - 1 : ((*n - 1 < i) ? *n - 1 : i);
            sum = 0.0f;
            if (col_start > col_end)
                continue;
            for (j = col_start; j <= col_end; ++j) {
                if (diag_is_unit && i == j)
                    sum += 1.0f;
                else
                    sum += fabsf(a[i + (j * *lda)]);
            }
            if (sum > result)
                result = sum;
        }
        return result;
    }

    sum = (float)(diag_is_unit ? diag_count : 0);
    for (j = 0; j < *n; ++j) {
        int row_start = upper ? 0 : j;
        int row_end = upper ? ((*m - 1 < j) ? *m - 1 : j) : *m - 1;
        if (row_start > row_end)
            continue;
        for (i = row_start; i <= row_end; ++i) {
            float value;
            if (diag_is_unit && i == j)
                continue;
            value = fabsf(a[i + (j * *lda)]);
            sum += value * value;
        }
    }

    return sqrtf(sum);
}
