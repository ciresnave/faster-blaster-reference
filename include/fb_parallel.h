/**
 * fb_parallel.h — Parallel Primitives (Sequential Reference Implementation)
 *
 * Provides reductions, prefix scans, sorts, gather/scatter, histogram, and
 * transform primitives.  The reference implementation is purely sequential;
 * the API is designed so that hardware-optimised backends (OpenMP, CUDA
 * Thrust, ROCm rocPRIM) can substitute the same function signatures.
 */
#ifndef FB_PARALLEL_H
#define FB_PARALLEL_H

#include "fb_rng.h" /* fb_status_t */
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* -------------------------------------------------------------------------
 * Reduction primitives (~20 ops)
 * -------------------------------------------------------------------------
 * All reductions operate on flat array of length n.
 * For multi-axis reductions, use fb_reduce_axis_* variants.
 * ------------------------------------------------------------------------- */

/* Sum reduction */
fb_status_t fb_reduce_sum_s(int n, const float *x, float *result);
fb_status_t fb_reduce_sum_d(int n, const double *x, double *result);
fb_status_t fb_reduce_sum_i32(int n, const int32_t *x, int64_t *result);
fb_status_t fb_reduce_sum_u32(int n, const uint32_t *x, uint64_t *result);

/* Product reduction */
fb_status_t fb_reduce_prod_s(int n, const float *x, float *result);
fb_status_t fb_reduce_prod_d(int n, const double *x, double *result);

/* Min / Max reduction */
fb_status_t fb_reduce_min_s(int n, const float *x, float *result);
fb_status_t fb_reduce_min_d(int n, const double *x, double *result);
fb_status_t fb_reduce_min_i32(int n, const int32_t *x, int32_t *result);
fb_status_t fb_reduce_max_s(int n, const float *x, float *result);
fb_status_t fb_reduce_max_d(int n, const double *x, double *result);
fb_status_t fb_reduce_max_i32(int n, const int32_t *x, int32_t *result);

/* ArgMin / ArgMax */
fb_status_t fb_reduce_argmin_s(int n, const float *x, int *idx_out);
fb_status_t fb_reduce_argmin_d(int n, const double *x, int *idx_out);
fb_status_t fb_reduce_argmax_s(int n, const float *x, int *idx_out);
fb_status_t fb_reduce_argmax_d(int n, const double *x, int *idx_out);

/* Norm reductions */
fb_status_t fb_reduce_norm1_s(int n, const float *x, float *result);
fb_status_t fb_reduce_norm1_d(int n, const double *x, double *result);
fb_status_t fb_reduce_norm2_s(int n, const float *x, float *result);
fb_status_t fb_reduce_norm2_d(int n, const double *x, double *result);
fb_status_t fb_reduce_norminf_s(int n, const float *x, float *result);
fb_status_t fb_reduce_norminf_d(int n, const double *x, double *result);

/* Variance / Standard deviation (population) */
fb_status_t fb_reduce_var_s(int n, const float *x, float *result);
fb_status_t fb_reduce_var_d(int n, const double *x, double *result);
fb_status_t fb_reduce_std_s(int n, const float *x, float *result);
fb_status_t fb_reduce_std_d(int n, const double *x, double *result);

/* Axis-wise reduction on 2-D matrix (row_major) */
fb_status_t fb_reduce_axis_sum_s(int rows, int cols, const float *A, int axis, float *out);
fb_status_t fb_reduce_axis_sum_d(int rows, int cols, const double *A, int axis, double *out);
fb_status_t fb_reduce_axis_max_s(int rows, int cols, const float *A, int axis, float *out);
fb_status_t fb_reduce_axis_max_d(int rows, int cols, const double *A, int axis, double *out);
fb_status_t fb_reduce_axis_min_s(int rows, int cols, const float *A, int axis, float *out);

/* -------------------------------------------------------------------------
 * Prefix Scan (inclusive and exclusive) (~16 ops)
 * ------------------------------------------------------------------------- */
fb_status_t fb_scan_sum_s(int n, const float *x, float *y, int inclusive);
fb_status_t fb_scan_sum_d(int n, const double *x, double *y, int inclusive);
fb_status_t fb_scan_sum_i32(int n, const int32_t *x, int64_t *y, int inclusive);
fb_status_t fb_scan_sum_u32(int n, const uint32_t *x, uint64_t *y, int inclusive);

fb_status_t fb_scan_min_s(int n, const float *x, float *y, int inclusive);
fb_status_t fb_scan_min_d(int n, const double *x, double *y, int inclusive);
fb_status_t fb_scan_max_s(int n, const float *x, float *y, int inclusive);
fb_status_t fb_scan_max_d(int n, const double *x, double *y, int inclusive);

fb_status_t fb_scan_prod_s(int n, const float *x, float *y, int inclusive);
fb_status_t fb_scan_prod_d(int n, const double *x, double *y, int inclusive);

/* Segmented scan (segments defined by flag array; flag[i]=1 → start of segment) */
fb_status_t fb_scan_segmented_sum_s(int n, const float *x, const int *flags, float *y, int inclusive);
fb_status_t fb_scan_segmented_sum_d(int n, const double *x, const int *flags, double *y, int inclusive);

/* -------------------------------------------------------------------------
 * Sorting (~16 ops)
 * ------------------------------------------------------------------------- */

/** Radix sort (unsigned 32-bit keys) — stable, ascending */
fb_status_t fb_sort_u32(int n, uint32_t *keys);
fb_status_t fb_sort_u64(int n, uint64_t *keys);

/** Sort-by-key: rearranges both keys and values */
fb_status_t fb_sort_by_key_s(int n, float *keys, float *values);
fb_status_t fb_sort_by_key_d(int n, double *keys, double *values);
fb_status_t fb_sort_by_key_u32(int n, uint32_t *keys, uint32_t *values);
fb_status_t fb_sort_by_key_i32(int n, int32_t *keys, int32_t *values);

/** Argsort: fills idx_out[i] = original position of i-th smallest element */
fb_status_t fb_argsort_s(int n, const float *x, int *idx_out);
fb_status_t fb_argsort_d(int n, const double *x, int *idx_out);

/** Top-k (partial sort): fill k_vals/k_idx with k largest elements */
fb_status_t fb_topk_s(int n, int k, const float *x, float *k_vals, int *k_idx);
fb_status_t fb_topk_d(int n, int k, const double *x, double *k_vals, int *k_idx);

/** Unique: compresses sorted array in-place, returns count of unique values */
fb_status_t fb_unique_u32(int n, const uint32_t *in, uint32_t *out, int *out_n);
fb_status_t fb_unique_i32(int n, const int32_t *in, int32_t *out, int *out_n);

/* -------------------------------------------------------------------------
 * Gather / Scatter (~12 ops)
 * ------------------------------------------------------------------------- */

/** Gather: out[i] = src[idx[i]] */
fb_status_t fb_gather_s(int n, const float *src, const int *idx, float *out);
fb_status_t fb_gather_d(int n, const double *src, const int *idx, double *out);
fb_status_t fb_gather_i32(int n, const int32_t *src, const int *idx, int32_t *out);

/** Scatter: dst[idx[i]] = src[i] */
fb_status_t fb_scatter_s(int n, const float *src, const int *idx, float *dst, int dst_size);
fb_status_t fb_scatter_d(int n, const double *src, const int *idx, double *dst, int dst_size);
fb_status_t fb_scatter_i32(int n, const int32_t *src, const int *idx, int32_t *dst, int dst_size);

/** Atomic scatter add: dst[idx[i]] += src[i] (sequentially safe here) */
fb_status_t fb_scatter_add_s(int n, const float *src, const int *idx, float *dst, int dst_size);
fb_status_t fb_scatter_add_d(int n, const double *src, const int *idx, double *dst, int dst_size);

/* Compress (remove elements where mask[i]==0) */
fb_status_t fb_compress_s(int n, const float *src, const int *mask, float *out, int *out_n);
fb_status_t fb_compress_d(int n, const double *src, const int *mask, double *out, int *out_n);

/* -------------------------------------------------------------------------
 * Element-wise Transforms (~8 ops)
 * ------------------------------------------------------------------------- */
typedef float (*fb_unary_func_s)(float);
typedef double (*fb_unary_func_d)(double);
typedef float (*fb_binary_func_s)(float, float);
typedef double (*fb_binary_func_d)(double, double);

fb_status_t fb_transform_s(int n, const float *x, float *y, fb_unary_func_s f);
fb_status_t fb_transform_d(int n, const double *x, double *y, fb_unary_func_d f);
fb_status_t fb_transform2_s(int n, const float *a, const float *b, float *y, fb_binary_func_s f);
fb_status_t fb_transform2_d(int n, const double *a, const double *b, double *y, fb_binary_func_d f);

/* Clamp */
fb_status_t fb_clamp_s(int n, const float *x, float lo, float hi, float *y);
fb_status_t fb_clamp_d(int n, const double *x, double lo, double hi, double *y);

/* -------------------------------------------------------------------------
 * Histogram
 * ------------------------------------------------------------------------- */
fb_status_t fb_histogram_s(int n, const float *x, float xmin, float xmax, int nbins, uint64_t *bins);
fb_status_t fb_histogram_d(int n, const double *x, double xmin, double xmax, int nbins, uint64_t *bins);
fb_status_t fb_histogram_u32(int n, const uint32_t *x, int nbins, uint64_t *bins);

#ifdef __cplusplus
}
#endif

#endif /* FB_PARALLEL_H */
