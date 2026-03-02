/**
 * fb_prim.c — Parallel Primitives Reference Implementation (Section 11)
 *
 * Sequential CPU reference for rocPRIM / CUB / Thrust style operations.
 */

#include "../include/fb_prim.h"
#include "complex_math_builtins.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * 11.1 Aggregation — reduce / scan
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_reduce(int n, const float *input, float *result) {
    if (!input || !result || n <= 0) { return FB_STATUS_INVALID_ARG; }
    float sum = 0.0f, c = 0.0f; /* Kahan */
    for (int i = 0; i < n; i++) {
        float y = input[i] - c;
        float t = sum + y;
        c = (t - sum) - y;
        sum = t;
    }
    *result = sum;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_reduce_device(int n, const float *input, float *result) {
    return fb_prim_reduce(n, input, result);
}
FBR_EXPORT fb_status_t fb_prim_reduce_block(int n, const float *input, float *result) {
    return fb_prim_reduce(n, input, result);
}
FBR_EXPORT fb_status_t fb_prim_reduce_warp(int n, const float *input, float *result) {
    return fb_prim_reduce(n, input, result);
}

FBR_EXPORT fb_status_t fb_prim_reduce_by_key(int n, const int *keys, const float *values,
                                   int *unique_keys, float *results, int *out_n) {
    if (!keys || !values || !unique_keys || !results || !out_n || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    int cnt = 0;
    float running = values[0];
    unique_keys[0] = keys[0];
    for (int i = 1; i < n; i++) {
        if (keys[i] == keys[i - 1]) {
            running += values[i];
        } else {
            results[cnt++] = running;
            unique_keys[cnt] = keys[i];
            running = values[i];
        }
    }
    results[cnt++] = running;
    *out_n = cnt;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_scan_inclusive(int n, const float *input, float *output) {
    if (!input || !output || n <= 0) { return FB_STATUS_INVALID_ARG; }
    output[0] = input[0];
    for (int i = 1; i < n; i++) { output[i] = output[i - 1] + input[i]; }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_scan_exclusive(int n, const float *input, float *output,
                                    float init) {
    if (!input || !output || n <= 0) { return FB_STATUS_INVALID_ARG; }
    output[0] = init;
    for (int i = 1; i < n; i++) { output[i] = output[i - 1] + input[i - 1]; }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_scan_by_key(int n, const int *keys, const float *values,
                                 float *output) {
    if (!keys || !values || !output || n <= 0) { return FB_STATUS_INVALID_ARG; }
    output[0] = values[0];
    for (int i = 1; i < n; i++) {
        output[i] = (keys[i] == keys[i - 1]) ? (output[i - 1] + values[i]) : values[i];
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.2 Transform
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_transform(int n, const float *input, float *output,
                               fb_prim_unary_f op) {
    if (!input || !output || !op || n <= 0) { return FB_STATUS_INVALID_ARG; }
    for (int i = 0; i < n; i++) { output[i] = op(input[i]); }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_transform_if(int n, const float *input, float *output,
                                  fb_prim_unary_f op,
                                  fb_prim_pred_float_f pred) {
    if (!input || !output || !op || !pred || n <= 0) { return FB_STATUS_INVALID_ARG; }
    for (int i = 0; i < n; i++) {
        output[i] = pred(input[i]) ? op(input[i]) : input[i];
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.3 Select / Filter
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_select_flagged(int n, const float *input, const int *flags,
                                    float *output, int *out_n) {
    if (!input || !flags || !output || !out_n || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    int cnt = 0;
    for (int i = 0; i < n; i++) {
        if (flags[i]) { output[cnt++] = input[i]; }
    }
    *out_n = cnt;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_select_if(int n, const float *input, float *output,
                               int *out_n, fb_prim_pred_float_f pred) {
    if (!input || !output || !out_n || !pred || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    int cnt = 0;
    for (int i = 0; i < n; i++) {
        if (pred(input[i])) { output[cnt++] = input[i]; }
    }
    *out_n = cnt;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.4 Unique
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_unique(int n, const float *input, float *output, int *out_n) {
    if (!input || !output || !out_n || n <= 0) { return FB_STATUS_INVALID_ARG; }
    output[0] = input[0];
    int cnt = 1;
    for (int i = 1; i < n; i++) {
        if (input[i] != input[i - 1]) { output[cnt++] = input[i]; }
    }
    *out_n = cnt;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_unique_by_key(int n, const float *keys, const float *values,
                                   float *keys_out, float *values_out, int *out_n) {
    if (!keys || !values || !keys_out || !values_out || !out_n || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    keys_out[0] = keys[0];
    values_out[0] = values[0];
    int cnt = 1;
    for (int i = 1; i < n; i++) {
        if (keys[i] != keys[i - 1]) {
            keys_out[cnt] = keys[i];
            values_out[cnt] = values[i];
            cnt++;
        }
    }
    *out_n = cnt;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.5 Histogram
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_histogram_even(int n, const float *samples,
                                    int num_bins, float lower, float upper,
                                    int *histogram) {
    if (!samples || !histogram || n <= 0 || num_bins <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    memset(histogram, 0, (size_t)num_bins * sizeof(int));
    float inv_width = (float)num_bins / (upper - lower);
    for (int i = 0; i < n; i++) {
        float v = samples[i];
        if (v < lower || v >= upper) { continue; }
        int bin = (int)((v - lower) * inv_width);
        if (bin >= num_bins) { bin = num_bins - 1; }
        histogram[bin]++;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_histogram_range(int n, const float *samples,
                                     int num_levels,
                                     const float *level_boundaries,
                                     int *histogram) {
    if (!samples || !level_boundaries || !histogram || n <= 0 || num_levels < 2) {
        return FB_STATUS_INVALID_ARG;
    }
    int num_bins = num_levels - 1;
    memset(histogram, 0, (size_t)num_bins * sizeof(int));
    for (int i = 0; i < n; i++) {
        float v = samples[i];
        for (int b = 0; b < num_bins; b++) {
            if (v >= level_boundaries[b] && v < level_boundaries[b + 1]) {
                histogram[b]++;
                break;
            }
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.6 Sort (using stdlib qsort for simplicity)
 * ========================================================================= */

static int _cmp_float_asc(const void *a, const void *b) {
    float fa = *(const float *)a;
    float fb = *(const float *)b;
    return (fa > fb) - (fa < fb);
}

FBR_EXPORT fb_status_t fb_prim_sort_keys(int n, float *keys) {
    if (!keys || n <= 0) { return FB_STATUS_INVALID_ARG; }
    qsort(keys, (size_t)n, sizeof(float), _cmp_float_asc);
    return FB_STATUS_SUCCESS;
}

static float *_sort_pairs_vals; /* thread-unsafe but sufficient for reference */
static int _cmp_pairs(const void *ai, const void *bi) {
    int ia = *(const int *)ai, ib = *(const int *)bi;
    float fa = _sort_pairs_vals[ia], fb2 = _sort_pairs_vals[ib];
    return (fa > fb2) - (fa < fb2);
}

FBR_EXPORT fb_status_t fb_prim_sort_pairs(int n, float *keys, float *values) {
    if (!keys || !values || n <= 0) { return FB_STATUS_INVALID_ARG; }
    int *idx = (int *)malloc((size_t)n * sizeof(int));
    if (!idx) { return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < n; i++) { idx[i] = i; }
    _sort_pairs_vals = keys;
    qsort(idx, (size_t)n, sizeof(int), _cmp_pairs);
    float *tmp_k = (float *)malloc((size_t)n * sizeof(float));
    float *tmp_v = (float *)malloc((size_t)n * sizeof(float));
    if (!tmp_k || !tmp_v) { free(idx); free(tmp_k); free(tmp_v); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < n; i++) { tmp_k[i] = keys[idx[i]]; tmp_v[i] = values[idx[i]]; }
    memcpy(keys, tmp_k, (size_t)n * sizeof(float));
    memcpy(values, tmp_v, (size_t)n * sizeof(float));
    free(idx); free(tmp_k); free(tmp_v);
    return FB_STATUS_SUCCESS;
}

static int _cmp_u32(const void *a, const void *b) {
    uint32_t ua = *(const uint32_t *)a, ub = *(const uint32_t *)b;
    return (int)(ua > ub) - (int)(ua < ub);
}

FBR_EXPORT fb_status_t fb_prim_radix_sort(int n, uint32_t *input, uint32_t *output,
                                int begin_bit, int end_bit) {
    if (!input || !output || n <= 0) { return FB_STATUS_INVALID_ARG; }
    (void)begin_bit; (void)end_bit; /* reference ignores bit range */
    memcpy(output, input, (size_t)n * sizeof(uint32_t));
    qsort(output, (size_t)n, sizeof(uint32_t), _cmp_u32);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_merge_sort(int n, float *input) {
    if (!input || n <= 0) { return FB_STATUS_INVALID_ARG; }
    qsort(input, (size_t)n, sizeof(float), _cmp_float_asc);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_partial_sort(int n, float *input, int k) {
    if (!input || n <= 0 || k <= 0) { return FB_STATUS_INVALID_ARG; }
    qsort(input, (size_t)n, sizeof(float), _cmp_float_asc);
    (void)k;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_nth_element(int n, float *input, int nth) {
    if (!input || n <= 0 || nth < 0 || nth >= n) { return FB_STATUS_INVALID_ARG; }
    qsort(input, (size_t)n, sizeof(float), _cmp_float_asc);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.7 Partition
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_partition(int n, const float *input, float *output,
                               int *n_selected, fb_prim_pred_float_f pred) {
    if (!input || !output || !n_selected || !pred || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    int lo = 0, hi = n - 1;
    float *tmp = (float *)malloc((size_t)n * sizeof(float));
    if (!tmp) { return FB_STATUS_ALLOC_FAILED; }
    /* Two-pass: selected first, rest after */
    for (int i = 0; i < n; i++) { if (pred(input[i])) { tmp[lo++] = input[i]; } }
    *n_selected = lo;
    for (int i = 0; i < n; i++) { if (!pred(input[i])) { tmp[lo++] = input[i]; } }
    (void)hi;
    memcpy(output, tmp, (size_t)n * sizeof(float));
    free(tmp);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_partition_three_way(int n, const float *input, float *output,
                                         float pivot, int *n_less, int *n_equal) {
    if (!input || !output || !n_less || !n_equal || n <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    int lo = 0, mid = 0, hi = n;
    float *tmp = (float *)malloc((size_t)n * sizeof(float));
    if (!tmp) { return FB_STATUS_ALLOC_FAILED; }
    /* Count first */
    int cnt_lt = 0, cnt_eq = 0;
    for (int i = 0; i < n; i++) {
        if (input[i] < pivot) cnt_lt++;
        else if (input[i] == pivot) cnt_eq++;
    }
    lo = 0; mid = cnt_lt; hi = cnt_lt + cnt_eq;
    int p0 = 0, p1 = cnt_lt, p2 = cnt_lt + cnt_eq;
    for (int i = 0; i < n; i++) {
        if (input[i] < pivot) { tmp[p0++] = input[i]; }
        else if (input[i] == pivot) { tmp[p1++] = input[i]; }
        else { tmp[p2++] = input[i]; }
    }
    (void)lo; (void)mid; (void)hi;
    memcpy(output, tmp, (size_t)n * sizeof(float));
    free(tmp);
    *n_less = cnt_lt;
    *n_equal = cnt_eq;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.8 Merge
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_merge(const float *in1, int n1,
                           const float *in2, int n2,
                           float *output) {
    if (!in1 || !in2 || !output || n1 < 0 || n2 < 0) { return FB_STATUS_INVALID_ARG; }
    int i = 0, j = 0, k = 0;
    while (i < n1 && j < n2) {
        output[k++] = (in1[i] <= in2[j]) ? in1[i++] : in2[j++];
    }
    while (i < n1) { output[k++] = in1[i++]; }
    while (j < n2) { output[k++] = in2[j++]; }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_merge_by_key(const float *keys1, const float *vals1, int n1,
                                  const float *keys2, const float *vals2, int n2,
                                  float *keys_out, float *vals_out) {
    if (!keys1 || !vals1 || !keys2 || !vals2 || !keys_out || !vals_out) {
        return FB_STATUS_INVALID_ARG;
    }
    int i = 0, j = 0, k = 0;
    while (i < n1 && j < n2) {
        if (keys1[i] <= keys2[j]) {
            keys_out[k] = keys1[i]; vals_out[k++] = vals1[i++];
        } else {
            keys_out[k] = keys2[j]; vals_out[k++] = vals2[j++];
        }
    }
    while (i < n1) { keys_out[k] = keys1[i]; vals_out[k++] = vals1[i++]; }
    while (j < n2) { keys_out[k] = keys2[j]; vals_out[k++] = vals2[j++]; }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.9 Adjacent Difference / Discontinuity
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_adjacent_difference(int n, const float *input, float *output) {
    if (!input || !output || n <= 0) { return FB_STATUS_INVALID_ARG; }
    output[0] = input[0];
    for (int i = 1; i < n; i++) { output[i] = input[i] - input[i - 1]; }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_discontinuity(int n, const float *input, int *flags) {
    if (!input || !flags || n <= 0) { return FB_STATUS_INVALID_ARG; }
    flags[0] = 1; /* first element always starts a segment */
    for (int i = 1; i < n; i++) {
        flags[i] = (input[i] != input[i - 1]) ? 1 : 0;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.10 Data Exchange / Shuffle
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_exchange_block_to_striped(int n, const float *input,
                                               float *output, int block_size) {
    if (!input || !output || n <= 0 || block_size <= 0) { return FB_STATUS_INVALID_ARG; }
    int n_blocks = (n + block_size - 1) / block_size;
    for (int i = 0; i < n; i++) {
        int block = i / block_size;
        int lane  = i % block_size;
        int dst   = lane * n_blocks + block;
        if (dst < n) { output[dst] = input[i]; }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_exchange_striped_to_block(int n, const float *input,
                                               float *output, int block_size) {
    if (!input || !output || n <= 0 || block_size <= 0) { return FB_STATUS_INVALID_ARG; }
    int n_blocks = (n + block_size - 1) / block_size;
    for (int i = 0; i < n; i++) {
        int lane  = i / n_blocks;
        int block = i % n_blocks;
        int dst   = block * block_size + lane;
        if (dst < n) { output[dst] = input[i]; }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_shuffle_up(int n, const float *input, float *output, int offset) {
    if (!input || !output || n <= 0) { return FB_STATUS_INVALID_ARG; }
    for (int i = 0; i < n; i++) {
        int src = i - offset;
        output[i] = (src >= 0) ? input[src] : 0.0f;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_shuffle_rotate(int n, const float *input, float *output,
                                    int offset) {
    if (!input || !output || n <= 0) { return FB_STATUS_INVALID_ARG; }
    for (int i = 0; i < n; i++) {
        int src = ((i - offset) % n + n) % n;
        output[i] = input[src];
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 11.11 Copy / Gather / Scatter
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_copy_if(int n, const float *input, float *output,
                             int *out_n, fb_prim_pred_float_f pred) {
    return fb_prim_select_if(n, input, output, out_n, pred);
}

FBR_EXPORT fb_status_t fb_prim_gather(int n, const float *input, const int *indices,
                            float *output) {
    if (!input || !indices || !output || n <= 0) { return FB_STATUS_INVALID_ARG; }
    for (int i = 0; i < n; i++) { output[i] = input[indices[i]]; }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_prim_scatter(int n, const float *input, const int *indices,
                             float *output, int out_size) {
    if (!input || !indices || !output || n <= 0) { return FB_STATUS_INVALID_ARG; }
    for (int i = 0; i < n; i++) {
        if (indices[i] >= 0 && indices[i] < out_size) {
            output[indices[i]] = input[i];
        }
    }
    return FB_STATUS_SUCCESS;
}
