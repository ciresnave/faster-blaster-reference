/*
 * parallel_reduce.c — Reductions and prefix scans
 *
 * All operations are sequential reference implementations (no SIMD/threads).
 * They provide the correct semantics and serve as the correctness oracle.
 *
 * All scalar reductions write the result through an output pointer and
 * return fb_status_t.  Axis reductions write an output array.
 */
#include "fb_parallel.h"
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * Full-tensor reductions — float
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_reduce_sum_s(int n, const float *x, float *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) acc += x[i];
    *result = (float)acc;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_prod_s(int n, const float *x, float *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    double acc = 1.0;
    for (int i = 0; i < n; ++i) acc *= x[i];
    *result = (float)acc;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_min_s(int n, const float *x, float *result) {
    if (!x || !result || n <= 0) return FB_STATUS_INVALID_ARG;
    float m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] < m) m = x[i];
    *result = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_max_s(int n, const float *x, float *result) {
    if (!x || !result || n <= 0) return FB_STATUS_INVALID_ARG;
    float m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] > m) m = x[i];
    *result = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_argmin_s(int n, const float *x, int *idx_out) {
    if (!x || !idx_out || n <= 0) return FB_STATUS_INVALID_ARG;
    int idx = 0;
    float m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] < m) { m = x[i]; idx = i; }
    *idx_out = idx;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_argmax_s(int n, const float *x, int *idx_out) {
    if (!x || !idx_out || n <= 0) return FB_STATUS_INVALID_ARG;
    int idx = 0;
    float m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] > m) { m = x[i]; idx = i; }
    *idx_out = idx;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_norm1_s(int n, const float *x, float *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) acc += (x[i] >= 0.0f ? x[i] : -x[i]);
    *result = (float)acc;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_norm2_s(int n, const float *x, float *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) acc += (double)x[i] * x[i];
    *result = (float)sqrtf((float)acc);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_norminf_s(int n, const float *x, float *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    float m = 0.0f;
    for (int i = 0; i < n; ++i) {
        float a = x[i] >= 0.0f ? x[i] : -x[i];
        if (a > m) m = a;
    }
    *result = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_var_s(int n, const float *x, float *result) {
    if (!result) return FB_STATUS_INVALID_ARG;
    if (!x || n < 2) {
        *result = 0.0f;
        return FB_STATUS_INVALID_ARG;
    }
    double sum = 0.0, sum2 = 0.0;
    for (int i = 0; i < n; ++i) { sum += x[i]; sum2 += (double)x[i] * x[i]; }
    double mean = sum / n;
    *result = (float)((sum2 / n) - (mean * mean));
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_std_s(int n, const float *x, float *result) {
    fb_status_t st = fb_reduce_var_s(n, x, result);
    if (st == FB_STATUS_SUCCESS) *result = sqrtf(*result);
    return st;
}

/* =========================================================================
 * Full-tensor reductions — double
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_reduce_sum_d(int n, const double *x, double *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) acc += x[i];
    *result = acc;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_prod_d(int n, const double *x, double *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    double acc = 1.0;
    for (int i = 0; i < n; ++i) acc *= x[i];
    *result = acc;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_min_d(int n, const double *x, double *result) {
    if (!x || !result || n <= 0) return FB_STATUS_INVALID_ARG;
    double m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] < m) m = x[i];
    *result = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_max_d(int n, const double *x, double *result) {
    if (!x || !result || n <= 0) return FB_STATUS_INVALID_ARG;
    double m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] > m) m = x[i];
    *result = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_argmin_d(int n, const double *x, int *idx_out) {
    if (!x || !idx_out || n <= 0) return FB_STATUS_INVALID_ARG;
    int idx = 0;
    double m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] < m) { m = x[i]; idx = i; }
    *idx_out = idx;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_argmax_d(int n, const double *x, int *idx_out) {
    if (!x || !idx_out || n <= 0) return FB_STATUS_INVALID_ARG;
    int idx = 0;
    double m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] > m) { m = x[i]; idx = i; }
    *idx_out = idx;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_norm1_d(int n, const double *x, double *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) acc += (x[i] >= 0.0 ? x[i] : -x[i]);
    *result = acc;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_norm2_d(int n, const double *x, double *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) acc += x[i] * x[i];
    *result = sqrt(acc);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_norminf_d(int n, const double *x, double *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    double m = 0.0;
    for (int i = 0; i < n; ++i) {
        double a = x[i] >= 0.0 ? x[i] : -x[i];
        if (a > m) m = a;
    }
    *result = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_var_d(int n, const double *x, double *result) {
    if (!result) return FB_STATUS_INVALID_ARG;
    if (!x || n < 2) {
        *result = 0.0;
        return FB_STATUS_INVALID_ARG;
    }
    double sum = 0.0, sum2 = 0.0;
    for (int i = 0; i < n; ++i) { sum += x[i]; sum2 += x[i] * x[i]; }
    double mean = sum / n;
    *result = (sum2 / n) - (mean * mean);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_std_d(int n, const double *x, double *result) {
    fb_status_t st = fb_reduce_var_d(n, x, result);
    if (st == FB_STATUS_SUCCESS) *result = sqrt(*result);
    return st;
}

/* =========================================================================
 * Full-tensor reductions — integer types
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_reduce_sum_i32(int n, const int32_t *x, int64_t *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    int64_t acc = 0;
    for (int i = 0; i < n; ++i) acc += x[i];
    *result = acc;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_min_i32(int n, const int32_t *x, int32_t *result) {
    if (!x || !result || n <= 0) return FB_STATUS_INVALID_ARG;
    int32_t m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] < m) m = x[i];
    *result = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_max_i32(int n, const int32_t *x, int32_t *result) {
    if (!x || !result || n <= 0) return FB_STATUS_INVALID_ARG;
    int32_t m = x[0];
    for (int i = 1; i < n; ++i) if (x[i] > m) m = x[i];
    *result = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_sum_u32(int n, const uint32_t *x, uint64_t *result) {
    if (!x || !result) return FB_STATUS_INVALID_ARG;
    uint64_t acc = 0;
    for (int i = 0; i < n; ++i) acc += x[i];
    *result = acc;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Axis-wise reductions on 2-D row-major matrices
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_reduce_axis_sum_s(int rows, int cols, const float *A, int axis, float *out) {
    if (!A || !out) return FB_STATUS_INVALID_ARG;
    if (axis == 0) {
        for (int c = 0; c < cols; ++c) out[c] = 0.0f;
        for (int r = 0; r < rows; ++r)
            for (int c = 0; c < cols; ++c) out[c] += A[r * cols + c];
    } else if (axis == 1) {
        for (int r = 0; r < rows; ++r) {
            float s = 0.0f;
            for (int c = 0; c < cols; ++c) s += A[r * cols + c];
            out[r] = s;
        }
    } else return FB_STATUS_INVALID_ARG;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_axis_sum_d(int rows, int cols, const double *A, int axis, double *out) {
    if (!A || !out) return FB_STATUS_INVALID_ARG;
    if (axis == 0) {
        for (int c = 0; c < cols; ++c) out[c] = 0.0;
        for (int r = 0; r < rows; ++r)
            for (int c = 0; c < cols; ++c) out[c] += A[r * cols + c];
    } else if (axis == 1) {
        for (int r = 0; r < rows; ++r) {
            double s = 0.0;
            for (int c = 0; c < cols; ++c) s += A[r * cols + c];
            out[r] = s;
        }
    } else return FB_STATUS_INVALID_ARG;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_axis_max_s(int rows, int cols, const float *A, int axis, float *out) {
    if (!A || !out) return FB_STATUS_INVALID_ARG;
    if (axis == 0) {
        for (int c = 0; c < cols; ++c) out[c] = -FLT_MAX;
        for (int r = 0; r < rows; ++r)
            for (int c = 0; c < cols; ++c)
                if (A[r * cols + c] > out[c]) out[c] = A[r * cols + c];
    } else if (axis == 1) {
        for (int r = 0; r < rows; ++r) {
            float m = -FLT_MAX;
            for (int c = 0; c < cols; ++c)
                if (A[r * cols + c] > m) m = A[r * cols + c];
            out[r] = m;
        }
    } else return FB_STATUS_INVALID_ARG;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_axis_max_d(int rows, int cols, const double *A, int axis, double *out) {
    if (!A || !out) return FB_STATUS_INVALID_ARG;
    if (axis == 0) {
        for (int c = 0; c < cols; ++c) out[c] = -DBL_MAX;
        for (int r = 0; r < rows; ++r)
            for (int c = 0; c < cols; ++c)
                if (A[r * cols + c] > out[c]) out[c] = A[r * cols + c];
    } else if (axis == 1) {
        for (int r = 0; r < rows; ++r) {
            double m = -DBL_MAX;
            for (int c = 0; c < cols; ++c)
                if (A[r * cols + c] > m) m = A[r * cols + c];
            out[r] = m;
        }
    } else return FB_STATUS_INVALID_ARG;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_reduce_axis_min_s(int rows, int cols, const float *A, int axis, float *out) {
    if (!A || !out) return FB_STATUS_INVALID_ARG;
    if (axis == 0) {
        for (int c = 0; c < cols; ++c) out[c] = FLT_MAX;
        for (int r = 0; r < rows; ++r)
            for (int c = 0; c < cols; ++c)
                if (A[r * cols + c] < out[c]) out[c] = A[r * cols + c];
    } else if (axis == 1) {
        for (int r = 0; r < rows; ++r) {
            float m = FLT_MAX;
            for (int c = 0; c < cols; ++c)
                if (A[r * cols + c] < m) m = A[r * cols + c];
            out[r] = m;
        }
    } else return FB_STATUS_INVALID_ARG;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Prefix scans
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_scan_sum_s(int n, const float *x, float *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    float acc = 0.0f;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { acc += x[i]; y[i] = acc; }
        else { y[i] = acc; acc += x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_sum_d(int n, const double *x, double *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { acc += x[i]; y[i] = acc; }
        else { y[i] = acc; acc += x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_sum_i32(int n, const int32_t *x, int64_t *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    int64_t acc = 0;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { acc += x[i]; y[i] = acc; }
        else { y[i] = acc; acc += x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_sum_u32(int n, const uint32_t *x, uint64_t *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    uint64_t acc = 0;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { acc += x[i]; y[i] = acc; }
        else { y[i] = acc; acc += x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_min_s(int n, const float *x, float *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    float acc = FLT_MAX;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { if (x[i] < acc) acc = x[i]; y[i] = acc; }
        else { y[i] = acc; if (x[i] < acc) acc = x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_min_d(int n, const double *x, double *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    double acc = DBL_MAX;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { if (x[i] < acc) acc = x[i]; y[i] = acc; }
        else { y[i] = acc; if (x[i] < acc) acc = x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_max_s(int n, const float *x, float *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    float acc = -FLT_MAX;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { if (x[i] > acc) acc = x[i]; y[i] = acc; }
        else { y[i] = acc; if (x[i] > acc) acc = x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_max_d(int n, const double *x, double *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    double acc = -DBL_MAX;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { if (x[i] > acc) acc = x[i]; y[i] = acc; }
        else { y[i] = acc; if (x[i] > acc) acc = x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_prod_s(int n, const float *x, float *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    float acc = 1.0f;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { acc *= x[i]; y[i] = acc; }
        else { y[i] = acc; acc *= x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_prod_d(int n, const double *x, double *y, int inclusive) {
    if (!x || !y) return FB_STATUS_INVALID_ARG;
    double acc = 1.0;
    for (int i = 0; i < n; ++i) {
        if (inclusive) { acc *= x[i]; y[i] = acc; }
        else { y[i] = acc; acc *= x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_segmented_sum_s(int n, const float *x, const int *flags, float *y, int inclusive) {
    if (!x || !flags || !y) return FB_STATUS_INVALID_ARG;
    float acc = 0.0f;
    for (int i = 0; i < n; ++i) {
        if (flags[i]) acc = 0.0f;
        if (inclusive) { acc += x[i]; y[i] = acc; }
        else { y[i] = acc; acc += x[i]; }
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scan_segmented_sum_d(int n, const double *x, const int *flags, double *y, int inclusive) {
    if (!x || !flags || !y) return FB_STATUS_INVALID_ARG;
    double acc = 0.0;
    for (int i = 0; i < n; ++i) {
        if (flags[i]) acc = 0.0;
        if (inclusive) { acc += x[i]; y[i] = acc; }
        else { y[i] = acc; acc += x[i]; }
    }
    return FB_STATUS_SUCCESS;
}