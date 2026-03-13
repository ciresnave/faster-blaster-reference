/**
 * fb_prim.h — Parallel Primitives Reference API (Section 11)
 *
 * Sequential reference for rocPRIM / CUB / Thrust style operations.
 * Naming: fb_prim_* functions correspond to the gap_analysis2 missing list.
 */
#ifndef FB_PRIM_H
#define FB_PRIM_H

#include "fbr_export.h"

#include "fb_rng.h" /* fb_status_t */
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Generic comparator typedef */
typedef int (*fb_prim_cmp_f)(const void *, const void *);
typedef int (*fb_prim_pred_f)(const void *);                  /* unary predicate → 0/1 */
typedef void *(*fb_prim_binop_f)(const void *, const void *); /* binary reduce op */

/* =========================================================================
 * 11.1 Aggregation aliases (reduce / scan)
 * ========================================================================= */

/** fb_prim_reduce — sum reduction of float array */
FBR_EXPORT fb_status_t fb_prim_reduce(int n, const float *input, float *result);

/** fb_prim_reduce_by_key — segmented reduction (int keys, float values) */
FBR_EXPORT fb_status_t fb_prim_reduce_by_key(int n, const int *keys, const float *values, int *unique_keys, float *results,
                                  int *out_n);

/** device / block / warp scope aliases (same as reduce in reference impl) */
FBR_EXPORT fb_status_t fb_prim_reduce_device(int n, const float *input, float *result);
FBR_EXPORT fb_status_t fb_prim_reduce_block(int n, const float *input, float *result);
FBR_EXPORT fb_status_t fb_prim_reduce_warp(int n, const float *input, float *result);

/** Scan variants (inclusive / exclusive prefix-sum) */
FBR_EXPORT fb_status_t fb_prim_scan_inclusive(int n, const float *input, float *output);
FBR_EXPORT fb_status_t fb_prim_scan_exclusive(int n, const float *input, float *output, float init);

/** Segmented scan */
FBR_EXPORT fb_status_t fb_prim_scan_by_key(int n, const int *keys, const float *values, float *output);

/* =========================================================================
 * 11.2 Transform
 * ========================================================================= */

typedef float (*fb_prim_unary_f)(float);
typedef int (*fb_prim_pred_float_f)(float);

FBR_EXPORT fb_status_t fb_prim_transform(int n, const float *input, float *output, fb_prim_unary_f op);
FBR_EXPORT fb_status_t fb_prim_transform_if(int n, const float *input, float *output, fb_prim_unary_f op,
                                 fb_prim_pred_float_f pred);

/* =========================================================================
 * 11.3 Select / Filter
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_select_flagged(int n, const float *input, const int *flags, float *output, int *out_n);
FBR_EXPORT fb_status_t fb_prim_select_if(int n, const float *input, float *output, int *out_n, fb_prim_pred_float_f pred);

/* =========================================================================
 * 11.4 Unique
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_unique(int n, const float *input, float *output, int *out_n);
FBR_EXPORT fb_status_t fb_prim_unique_by_key(int n, const float *keys, const float *values, float *keys_out, float *values_out,
                                  int *out_n);

/* =========================================================================
 * 11.5 Histogram
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_histogram_even(int n, const float *samples, int num_bins, float lower, float upper, int *histogram);
FBR_EXPORT fb_status_t fb_prim_histogram_range(int n, const float *samples, int num_levels, const float *level_boundaries,
                                    int *histogram);

/* =========================================================================
 * 11.6 Sort
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_sort_keys(int n, float *keys);
FBR_EXPORT fb_status_t fb_prim_sort_pairs(int n, float *keys, float *values);
FBR_EXPORT fb_status_t fb_prim_radix_sort(int n, uint32_t *input, uint32_t *output, int begin_bit, int end_bit);
FBR_EXPORT fb_status_t fb_prim_merge_sort(int n, float *input);
FBR_EXPORT fb_status_t fb_prim_partial_sort(int n, float *input, int k);
FBR_EXPORT fb_status_t fb_prim_nth_element(int n, float *input, int nth);

/* =========================================================================
 * 11.7 Partition
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_partition(int n, const float *input, float *output, int *n_selected, fb_prim_pred_float_f pred);
FBR_EXPORT fb_status_t fb_prim_partition_three_way(int n, const float *input, float *output, float pivot, int *n_less,
                                        int *n_equal);

/* =========================================================================
 * 11.8 Merge
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_merge(const float *in1, int n1, const float *in2, int n2, float *output);
FBR_EXPORT fb_status_t fb_prim_merge_by_key(const float *keys1, const float *vals1, int n1, const float *keys2, const float *vals2,
                                 int n2, float *keys_out, float *vals_out);

/* =========================================================================
 * 11.9 Adjacent Difference / Discontinuity
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_adjacent_difference(int n, const float *input, float *output);
FBR_EXPORT fb_status_t fb_prim_discontinuity(int n, const float *input, int *flags);

/* =========================================================================
 * 11.10 Data Exchange / Shuffle
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_exchange_block_to_striped(int n, const float *input, float *output, int block_size);
FBR_EXPORT fb_status_t fb_prim_exchange_striped_to_block(int n, const float *input, float *output, int block_size);
FBR_EXPORT fb_status_t fb_prim_shuffle_up(int n, const float *input, float *output, int offset);
FBR_EXPORT fb_status_t fb_prim_shuffle_rotate(int n, const float *input, float *output, int offset);
FBR_EXPORT fb_status_t fb_prim_shuffle_down(int n, const float *input, float *output, int offset);
FBR_EXPORT fb_status_t fb_prim_shuffle_xor(int n, const float *input, float *output, int mask);

/* =========================================================================
 * 11.11 Copy / Gather / Scatter
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_copy_if(int n, const float *input, float *output, int *out_n, fb_prim_pred_float_f pred);
FBR_EXPORT fb_status_t fb_prim_gather(int n, const float *input, const int *indices, float *output);
FBR_EXPORT fb_status_t fb_prim_scatter(int n, const float *input, const int *indices, float *output, int out_size);

/* =========================================================================
 * 11.12 Fill / Sequence / Generate
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_fill(int n, float *output, float value);
FBR_EXPORT fb_status_t fb_prim_sequence(int n, float *output, float init, float step);
FBR_EXPORT fb_status_t fb_prim_generate(int n, float *output, float (*gen)(int));

/* =========================================================================
 * 11.13 Count / Find
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_count(int n, const float *input, float target, int *count);
FBR_EXPORT fb_status_t fb_prim_count_if(int n, const float *input, int *count, fb_prim_pred_float_f pred);
FBR_EXPORT fb_status_t fb_prim_find(int n, const float *input, float target, int *idx);

/* =========================================================================
 * 11.14 Binary Search (sorted arrays)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_binary_search(int n, const float *sorted_input, float target, int *found);
FBR_EXPORT fb_status_t fb_prim_lower_bound(int n, const float *sorted_input, float target, int *idx);
FBR_EXPORT fb_status_t fb_prim_upper_bound(int n, const float *sorted_input, float target, int *idx);

/* =========================================================================
 * 11.15 Set Operations (sorted arrays)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_set_union(const float *a, int na, const float *b, int nb, float *out, int *out_n);
FBR_EXPORT fb_status_t fb_prim_set_intersection(const float *a, int na, const float *b, int nb, float *out, int *out_n);
FBR_EXPORT fb_status_t fb_prim_set_difference(const float *a, int na, const float *b, int nb, float *out, int *out_n);

/* =========================================================================
 * 11.16 Comparison
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_prim_mismatch(int n, const float *a, const float *b, int *idx);
FBR_EXPORT fb_status_t fb_prim_equal(int n, const float *a, const float *b, int *result);

#ifdef __cplusplus
}
#endif

#endif /* FB_PRIM_H */
