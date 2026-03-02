/*
 * parallel_data.c — Gather, scatter, transform, histogram
 *
 * Reference implementations: sequential, correct, no SIMD or threads.
 */
#include "fb_parallel.h"
#include <float.h>
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * Gather / Scatter
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_gather_s(int n, const float *src, const int *idx, float *dst) {
    for (int i = 0; i < n; ++i)
        dst[i] = src[idx[i]];
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_gather_d(int n, const double *src, const int *idx, double *dst) {
    for (int i = 0; i < n; ++i)
        dst[i] = src[idx[i]];
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_gather_i32(int n, const int32_t *src, const int *idx, int32_t *dst) {
    for (int i = 0; i < n; ++i)
        dst[i] = src[idx[i]];
    return FB_STATUS_SUCCESS;
}

/* scatter: dst[idx[i]] = src[i]  (last-write-wins for duplicates) */
FBR_EXPORT fb_status_t fb_scatter_s(int n, const float *src, const int *idx, float *dst, int dst_size) {
    for (int i = 0; i < n; ++i) {
        if (idx[i] < 0 || idx[i] >= dst_size)
            return FB_STATUS_INVALID_ARG;
        dst[idx[i]] = src[i];
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scatter_d(int n, const double *src, const int *idx, double *dst, int dst_size) {
    for (int i = 0; i < n; ++i) {
        if (idx[i] < 0 || idx[i] >= dst_size)
            return FB_STATUS_INVALID_ARG;
        dst[idx[i]] = src[i];
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scatter_i32(int n, const int32_t *src, const int *idx, int32_t *dst, int dst_size) {
    for (int i = 0; i < n; ++i) {
        if (idx[i] < 0 || idx[i] >= dst_size)
            return FB_STATUS_INVALID_ARG;
        dst[idx[i]] = src[i];
    }
    return FB_STATUS_SUCCESS;
}

/* scatter_add: dst[idx[i]] += src[i] */
FBR_EXPORT fb_status_t fb_scatter_add_s(int n, const float *src, const int *idx, float *dst, int dst_size) {
    for (int i = 0; i < n; ++i) {
        if (idx[i] < 0 || idx[i] >= dst_size)
            return FB_STATUS_INVALID_ARG;
        dst[idx[i]] += src[i];
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_scatter_add_d(int n, const double *src, const int *idx, double *dst, int dst_size) {
    for (int i = 0; i < n; ++i) {
        if (idx[i] < 0 || idx[i] >= dst_size)
            return FB_STATUS_INVALID_ARG;
        dst[idx[i]] += src[i];
    }
    return FB_STATUS_SUCCESS;
}

/* compress (stream compaction): copy src[i] to out where mask[i] != 0.
 * Stores count of selected elements in *out_n. */
FBR_EXPORT fb_status_t fb_compress_s(int n, const float *src, const int *mask, float *out, int *out_n) {
    if (!src || !mask || !out || !out_n)
        return FB_STATUS_INVALID_ARG;
    int cnt = 0;
    for (int i = 0; i < n; ++i)
        if (mask[i])
            out[cnt++] = src[i];
    *out_n = cnt;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_compress_d(int n, const double *src, const int *mask, double *out, int *out_n) {
    if (!src || !mask || !out || !out_n)
        return FB_STATUS_INVALID_ARG;
    int cnt = 0;
    for (int i = 0; i < n; ++i)
        if (mask[i])
            out[cnt++] = src[i];
    *out_n = cnt;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Element-wise transforms (unary and binary)
 * ========================================================================= */

/* fb_transform_s: apply a unary function pointer to each element */
FBR_EXPORT fb_status_t fb_transform_s(int n, const float *x, float *y, float (*fn)(float)) {
    for (int i = 0; i < n; ++i)
        y[i] = fn(x[i]);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_transform_d(int n, const double *x, double *y, double (*fn)(double)) {
    for (int i = 0; i < n; ++i)
        y[i] = fn(x[i]);
    return FB_STATUS_SUCCESS;
}

/* fb_transform2_s: apply a binary function to element pairs */
FBR_EXPORT fb_status_t fb_transform2_s(int n, const float *x, const float *z, float *y, float (*fn)(float, float)) {
    for (int i = 0; i < n; ++i)
        y[i] = fn(x[i], z[i]);
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_transform2_d(int n, const double *x, const double *z, double *y, double (*fn)(double, double)) {
    for (int i = 0; i < n; ++i)
        y[i] = fn(x[i], z[i]);
    return FB_STATUS_SUCCESS;
}

/* clamp: y[i] = min(max(x[i], lo), hi) */
FBR_EXPORT fb_status_t fb_clamp_s(int n, const float *x, float lo, float hi, float *y) {
    for (int i = 0; i < n; ++i) {
        float v = x[i];
        if (v < lo)
            v = lo;
        if (v > hi)
            v = hi;
        y[i] = v;
    }
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_clamp_d(int n, const double *x, double lo, double hi, double *y) {
    for (int i = 0; i < n; ++i) {
        double v = x[i];
        if (v < lo)
            v = lo;
        if (v > hi)
            v = hi;
        y[i] = v;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Histograms
 * ========================================================================= */

/* Integer histogram: bins[i] = count of x[j] == i  (i in [0, nbins)) */
FBR_EXPORT fb_status_t fb_histogram_u32(int n, const uint32_t *x, int nbins, uint64_t *bins) {
    if (!x || !bins || nbins <= 0)
        return FB_STATUS_INVALID_ARG;
    memset(bins, 0, (size_t)nbins * sizeof(uint64_t));
    for (int i = 0; i < n; ++i)
        if ((int)x[i] < nbins)
            bins[x[i]]++;
    return FB_STATUS_SUCCESS;
}

/* Float histogram: uniform bins over [xmin, xmax] */
FBR_EXPORT fb_status_t fb_histogram_s(int n, const float *x, float xmin, float xmax, int nbins, uint64_t *bins) {
    if (!x || !bins || nbins <= 0 || xmax <= xmin)
        return FB_STATUS_INVALID_ARG;
    memset(bins, 0, (size_t)nbins * sizeof(uint64_t));
    float scale = (float)nbins / (xmax - xmin);
    for (int i = 0; i < n; ++i) {
        float v = x[i];
        if (v < xmin || v > xmax)
            continue;
        int b = (int)((v - xmin) * scale);
        if (b >= nbins)
            b = nbins - 1;
        bins[b]++;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_histogram_d(int n, const double *x, double xmin, double xmax, int nbins, uint64_t *bins) {
    if (!x || !bins || nbins <= 0 || xmax <= xmin)
        return FB_STATUS_INVALID_ARG;
    memset(bins, 0, (size_t)nbins * sizeof(uint64_t));
    double scale = (double)nbins / (xmax - xmin);
    for (int i = 0; i < n; ++i) {
        double v = x[i];
        if (v < xmin || v > xmax)
            continue;
        int b = (int)((v - xmin) * scale);
        if (b >= nbins)
            b = nbins - 1;
        bins[b]++;
    }
    return FB_STATUS_SUCCESS;
}
