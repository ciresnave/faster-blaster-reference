/*
 * parallel_sort.c — Sorting, argsort, topk, unique
 *
 * Reference implementations: sequential, correct, no SIMD or threads.
 */
#include "fb_parallel.h"
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * LSD radix sort (8-bit digits, stable)
 * ========================================================================= */
static void radix_sort_u32_pass(uint32_t *in, uint32_t *out, int n, int shift) {
    int cnt[256] = {0};
    for (int i = 0; i < n; ++i) cnt[(in[i] >> shift) & 0xFF]++;
    int pfx[256];
    pfx[0] = 0;
    for (int i = 1; i < 256; ++i) pfx[i] = pfx[i - 1] + cnt[i - 1];
    for (int i = 0; i < n; ++i) out[pfx[(in[i] >> shift) & 0xFF]++] = in[i];
}

FBR_EXPORT fb_status_t fb_sort_u32(int n, uint32_t *keys) {
    uint32_t *tmp = (uint32_t *)malloc((size_t)n * sizeof(uint32_t));
    if (!tmp) return FB_STATUS_ALLOC_FAILED;
    radix_sort_u32_pass(keys, tmp, n, 0);
    radix_sort_u32_pass(tmp, keys, n, 8);
    radix_sort_u32_pass(keys, tmp, n, 16);
    radix_sort_u32_pass(tmp, keys, n, 24);
    free(tmp);
    return FB_STATUS_SUCCESS;
}

static void radix_sort_u64_pass(uint64_t *in, uint64_t *out, int n, int shift) {
    int cnt[256] = {0};
    for (int i = 0; i < n; ++i) cnt[(in[i] >> shift) & 0xFF]++;
    int pfx[256];
    pfx[0] = 0;
    for (int i = 1; i < 256; ++i) pfx[i] = pfx[i - 1] + cnt[i - 1];
    for (int i = 0; i < n; ++i) out[pfx[(in[i] >> shift) & 0xFF]++] = in[i];
}

FBR_EXPORT fb_status_t fb_sort_u64(int n, uint64_t *keys) {
    uint64_t *tmp = (uint64_t *)malloc((size_t)n * sizeof(uint64_t));
    if (!tmp) return FB_STATUS_ALLOC_FAILED;
    uint64_t *src = keys, *dst = tmp;
    for (int s = 0; s < 64; s += 8) {
        radix_sort_u64_pass(src, dst, n, s);
        uint64_t *swap = src; src = dst; dst = swap;
    }
    if (src != keys) memcpy(keys, src, (size_t)n * sizeof(uint64_t));
    free(tmp);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Sort by key — float keys
 * ========================================================================= */
typedef struct { float key; float val; } kv_ff;
typedef struct { double key; double val; } kv_dd;
typedef struct { uint32_t key; uint32_t val; } kv_uu;
typedef struct { int32_t key; int32_t val; } kv_ii;

static int cmp_kv_ff(const void *a, const void *b) {
    float ka = ((const kv_ff *)a)->key, kb = ((const kv_ff *)b)->key;
    return (ka > kb) - (ka < kb);
}
static int cmp_kv_dd(const void *a, const void *b) {
    double ka = ((const kv_dd *)a)->key, kb = ((const kv_dd *)b)->key;
    return (ka > kb) - (ka < kb);
}
static int cmp_kv_uu(const void *a, const void *b) {
    uint32_t ka = ((const kv_uu *)a)->key, kb = ((const kv_uu *)b)->key;
    return (ka > kb) - (ka < kb);
}
static int cmp_kv_ii(const void *a, const void *b) {
    int32_t ka = ((const kv_ii *)a)->key, kb = ((const kv_ii *)b)->key;
    return (ka > kb) - (ka < kb);
}

FBR_EXPORT fb_status_t fb_sort_by_key_s(int n, float *keys, float *values) {
    kv_ff *kv = (kv_ff *)malloc((size_t)n * sizeof(kv_ff));
    if (!kv) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; ++i) { kv[i].key = keys[i]; kv[i].val = values[i]; }
    qsort(kv, (size_t)n, sizeof(kv_ff), cmp_kv_ff);
    for (int i = 0; i < n; ++i) { keys[i] = kv[i].key; values[i] = kv[i].val; }
    free(kv);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sort_by_key_d(int n, double *keys, double *values) {
    kv_dd *kv = (kv_dd *)malloc((size_t)n * sizeof(kv_dd));
    if (!kv) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; ++i) { kv[i].key = keys[i]; kv[i].val = values[i]; }
    qsort(kv, (size_t)n, sizeof(kv_dd), cmp_kv_dd);
    for (int i = 0; i < n; ++i) { keys[i] = kv[i].key; values[i] = kv[i].val; }
    free(kv);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sort_by_key_u32(int n, uint32_t *keys, uint32_t *values) {
    kv_uu *kv = (kv_uu *)malloc((size_t)n * sizeof(kv_uu));
    if (!kv) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; ++i) { kv[i].key = keys[i]; kv[i].val = values[i]; }
    qsort(kv, (size_t)n, sizeof(kv_uu), cmp_kv_uu);
    for (int i = 0; i < n; ++i) { keys[i] = kv[i].key; values[i] = kv[i].val; }
    free(kv);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sort_by_key_i32(int n, int32_t *keys, int32_t *values) {
    kv_ii *kv = (kv_ii *)malloc((size_t)n * sizeof(kv_ii));
    if (!kv) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; ++i) { kv[i].key = keys[i]; kv[i].val = values[i]; }
    qsort(kv, (size_t)n, sizeof(kv_ii), cmp_kv_ii);
    for (int i = 0; i < n; ++i) { keys[i] = kv[i].key; values[i] = kv[i].val; }
    free(kv);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Argsort: returns indices that would sort x
 * ========================================================================= */
typedef struct { int idx; float sv; } idx_sf;
typedef struct { int idx; double sd; } idx_sd;

static int cmp_idx_sf(const void *a, const void *b) {
    float va = ((const idx_sf *)a)->sv, vb = ((const idx_sf *)b)->sv;
    return (va > vb) - (va < vb);
}
static int cmp_idx_sd(const void *a, const void *b) {
    double va = ((const idx_sd *)a)->sd, vb = ((const idx_sd *)b)->sd;
    return (va > vb) - (va < vb);
}

FBR_EXPORT fb_status_t fb_argsort_s(int n, const float *x, int *idx_out) {
    idx_sf *tmp = (idx_sf *)malloc((size_t)n * sizeof(idx_sf));
    if (!tmp) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; ++i) { tmp[i].idx = i; tmp[i].sv = x[i]; }
    qsort(tmp, (size_t)n, sizeof(idx_sf), cmp_idx_sf);
    for (int i = 0; i < n; ++i) idx_out[i] = tmp[i].idx;
    free(tmp);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_argsort_d(int n, const double *x, int *idx_out) {
    idx_sd *tmp = (idx_sd *)malloc((size_t)n * sizeof(idx_sd));
    if (!tmp) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; ++i) { tmp[i].idx = i; tmp[i].sd = x[i]; }
    qsort(tmp, (size_t)n, sizeof(idx_sd), cmp_idx_sd);
    for (int i = 0; i < n; ++i) idx_out[i] = tmp[i].idx;
    free(tmp);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Top-K: find k largest values with their original indices
 * =========================================================================
 * Strategy: sort a copy (with index tracking) then pick top-k.
 */
typedef struct { float  val; int idx; } kv_topk_s;
typedef struct { double val; int idx; } kv_topk_d;

static int cmp_topk_s_desc(const void *a, const void *b) {
    float va = ((const kv_topk_s *)a)->val, vb = ((const kv_topk_s *)b)->val;
    return (va < vb) - (va > vb); /* descending */
}
static int cmp_topk_d_desc(const void *a, const void *b) {
    double va = ((const kv_topk_d *)a)->val, vb = ((const kv_topk_d *)b)->val;
    return (va < vb) - (va > vb); /* descending */
}

FBR_EXPORT fb_status_t fb_topk_s(int n, int k, const float *x, float *k_vals, int *k_idx) {
    if (k <= 0 || k > n || !x || !k_vals || !k_idx) return FB_STATUS_INVALID_ARG;
    kv_topk_s *tmp = (kv_topk_s *)malloc((size_t)n * sizeof(kv_topk_s));
    if (!tmp) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; ++i) { tmp[i].val = x[i]; tmp[i].idx = i; }
    qsort(tmp, (size_t)n, sizeof(kv_topk_s), cmp_topk_s_desc);
    for (int i = 0; i < k; ++i) { k_vals[i] = tmp[i].val; k_idx[i] = tmp[i].idx; }
    free(tmp);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_topk_d(int n, int k, const double *x, double *k_vals, int *k_idx) {
    if (k <= 0 || k > n || !x || !k_vals || !k_idx) return FB_STATUS_INVALID_ARG;
    kv_topk_d *tmp = (kv_topk_d *)malloc((size_t)n * sizeof(kv_topk_d));
    if (!tmp) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; ++i) { tmp[i].val = x[i]; tmp[i].idx = i; }
    qsort(tmp, (size_t)n, sizeof(kv_topk_d), cmp_topk_d_desc);
    for (int i = 0; i < k; ++i) { k_vals[i] = tmp[i].val; k_idx[i] = tmp[i].idx; }
    free(tmp);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Unique: copy sorted array to out, deduplicating consecutively equal items.
 * Returns count in *out_n.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_unique_u32(int n, const uint32_t *in, uint32_t *out, int *out_n) {
    if (!in || !out || !out_n || n < 0) return FB_STATUS_INVALID_ARG;
    if (n == 0) { *out_n = 0; return FB_STATUS_SUCCESS; }
    int cnt = 0;
    out[cnt++] = in[0];
    for (int i = 1; i < n; ++i)
        if (in[i] != out[cnt - 1]) out[cnt++] = in[i];
    *out_n = cnt;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_unique_i32(int n, const int32_t *in, int32_t *out, int *out_n) {
    if (!in || !out || !out_n || n < 0) return FB_STATUS_INVALID_ARG;
    if (n == 0) { *out_n = 0; return FB_STATUS_SUCCESS; }
    int cnt = 0;
    out[cnt++] = in[0];
    for (int i = 1; i < n; ++i)
        if (in[i] != out[cnt - 1]) out[cnt++] = in[i];
    *out_n = cnt;
    return FB_STATUS_SUCCESS;
}