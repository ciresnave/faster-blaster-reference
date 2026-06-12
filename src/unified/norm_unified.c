/*
 * norm_unified.c — fb_norm_unified() reference implementation
 *
 * Supports: Batch, Layer, Instance, Group, RMS, L1, L2, Max, MinMax, Z-Score.
 * All operations are on row-major matrices.
 */
#include "fb_unified.h"
#include "prec_convert.h"  /* BF16/FP16 ↔ FP32 helpers */
#include <stdlib.h>
#include <string.h>

/* Helper: mean and variance of array x[n] */
static void mean_var(const float *x, int n, float *mu_out, float *var_out) {
    double s = 0.0, s2 = 0.0;
    for (int i = 0; i < n; ++i) {
        s += x[i];
        s2 += (double)x[i] * x[i];
    }
    double mu = s / n;
    *mu_out = (float)mu;
    *var_out = (float)(s2 / n - mu * mu);
}

static void mean_var_d(const double *x, int n, double *mu_out, double *var_out) {
    double s = 0.0, s2 = 0.0;
    for (int i = 0; i < n; ++i) {
        s += x[i];
        s2 += x[i] * x[i];
    }
    double mu = s / n;
    *mu_out = mu;
    *var_out = s2 / n - mu * mu;
}

static inline void store_stats_f(float *mean_out, float *var_out, int idx, float mu, float var) {
    if (mean_out)
        mean_out[idx] = mu;
    if (var_out)
        var_out[idx] = var;
}

static inline void store_stats_d(double *mean_out, double *var_out, int idx, double mu, double var) {
    if (mean_out)
        mean_out[idx] = mu;
    if (var_out)
        var_out[idx] = var;
}

FBR_EXPORT fb_status_t fb_norm_unified(fb_norm_type_t norm_type, fb_precision_t precision, const void *input, void *output,
                            size_t rows, size_t cols, size_t num_groups, float eps, const void *gamma,
                            const void *beta_p, void *mean_out, void *var_out) {
    /* Adapt to internal variable names used by the body below */
    const void *x = input;
    void *y = output;
    const void *gamma_ptr = gamma;
    const void *beta_ptr = beta_p;
    int batch_size = (int)rows;
    int channels = (int)cols;
    int spatial = 1; /* no separate spatial dim in this signature */
    int n_groups = (int)(num_groups > 0 ? num_groups : 1);

    if (!x || !y || rows == 0 || cols == 0)
        return FB_STATUS_INVALID_ARG;
    if (eps <= 0.0f)
        eps = 1e-5f;
    if (norm_type == FB_NORM_GROUP && (num_groups == 0 || (cols % num_groups) != 0))
        return FB_STATUS_INVALID_ARG;

    /* BF16/FP16: expand to FP32, run FP32 path, compress output back */
    if (precision == FB_PREC_BF16 || precision == FB_PREC_FP16) {
        int total = batch_size * channels * spatial;
        int is_bf16 = (precision == FB_PREC_BF16);
        float *in_f  = is_bf16 ? expand_bf16(x, total) : expand_fp16(x, total);
        float *out_f = (float *)malloc((size_t)total * sizeof(float));
        float *gam_f = gamma_ptr ? (is_bf16 ? expand_bf16(gamma_ptr, channels) : expand_fp16(gamma_ptr, channels)) : NULL;
        float *bet_f = beta_ptr  ? (is_bf16 ? expand_bf16(beta_ptr,  channels) : expand_fp16(beta_ptr,  channels)) : NULL;
        if (!in_f || !out_f) { free(in_f); free(out_f); free(gam_f); free(bet_f); return FB_STATUS_ALLOC_FAILED; }
        fb_status_t st = fb_norm_unified(norm_type, FB_PREC_FP32, in_f, out_f,
                                         rows, cols, num_groups, eps, gam_f, bet_f, mean_out, var_out);
        if (st == FB_STATUS_SUCCESS) {
            if (is_bf16) compress_bf16(out_f, y, total);
            else         compress_fp16(out_f, y, total);
        }
        free(in_f); free(out_f); free(gam_f); free(bet_f);
        return st;
    }

    /* Only FP32 and FP64 implemented in reference */
    if (precision != FB_PREC_FP32 && precision != FB_PREC_FP64)
        return FB_STATUS_NOT_SUPPORTED;

    int total = batch_size * channels * spatial;

    /* ------------------------------------------------------------------ */
    if (precision == FB_PREC_FP32) {
        const float *px = (const float *)x;
        float *py = (float *)y;
        const float *gamma = (const float *)gamma_ptr;
        const float *beta = (const float *)beta_ptr;
        float *mean_stats = (float *)mean_out;
        float *var_stats = (float *)var_out;

        switch (norm_type) {
        case FB_NORM_BATCH:
            /* Per-channel normalisation over (batch, spatial) */
            for (int c = 0; c < channels; ++c) {
                float mu, var;
                /* Collect values for channel c */
                int cnt = batch_size * spatial;
                float *tmp = (float *)malloc(cnt * sizeof(float));
                if (!tmp)
                    return FB_STATUS_ALLOC_FAILED;
                int k = 0;
                for (int b = 0; b < batch_size; ++b)
                    for (int s = 0; s < spatial; ++s)
                        tmp[k++] = px[(b * channels + c) * spatial + s];
                mean_var(tmp, cnt, &mu, &var);
                free(tmp);
                store_stats_f(mean_stats, var_stats, c, mu, var);
                float inv_std = 1.0f / sqrtf(var + eps);
                float g = gamma ? gamma[c] : 1.0f;
                float bt = beta ? beta[c] : 0.0f;
                for (int b = 0; b < batch_size; ++b)
                    for (int s = 0; s < spatial; ++s) {
                        int idx = (b * channels + c) * spatial + s;
                        py[idx] = g * (px[idx] - mu) * inv_std + bt;
                    }
            }
            return FB_STATUS_SUCCESS;

        case FB_NORM_LAYER:
            /* Per-sample: normalise over (channels, spatial) */
            for (int b = 0; b < batch_size; ++b) {
                int n = channels * spatial;
                float mu, var;
                mean_var(px + b * n, n, &mu, &var);
                store_stats_f(mean_stats, var_stats, b, mu, var);
                float inv_std = 1.0f / sqrtf(var + eps);
                for (int i = 0; i < n; ++i) {
                    int idx = b * n + i;
                    float g = gamma ? gamma[i] : 1.0f;
                    float bt = beta ? beta[i] : 0.0f;
                    py[idx] = g * (px[idx] - mu) * inv_std + bt;
                }
            }
            return FB_STATUS_SUCCESS;

        case FB_NORM_INSTANCE:
            /* Per-sample per-channel: normalise over spatial */
            for (int b = 0; b < batch_size; ++b)
                for (int c = 0; c < channels; ++c) {
                    float mu, var;
                    const float *xbc = px + (b * channels + c) * spatial;
                    float *ybc = py + (b * channels + c) * spatial;
                    mean_var(xbc, spatial, &mu, &var);
                    store_stats_f(mean_stats, var_stats, (b * channels) + c, mu, var);
                    float inv_std = 1.0f / sqrtf(var + eps);
                    float g = gamma ? gamma[c] : 1.0f;
                    float bt = beta ? beta[c] : 0.0f;
                    for (int s = 0; s < spatial; ++s)
                        ybc[s] = g * (xbc[s] - mu) * inv_std + bt;
                }
            return FB_STATUS_SUCCESS;

        case FB_NORM_GROUP: {
            int group_ch = channels / n_groups;
            for (int b = 0; b < batch_size; ++b)
                for (int g_idx = 0; g_idx < n_groups; ++g_idx) {
                    int cnt = group_ch * spatial;
                    float *tmp = (float *)malloc(cnt * sizeof(float));
                    if (!tmp)
                        return FB_STATUS_ALLOC_FAILED;
                    int k = 0;
                    for (int c = g_idx * group_ch; c < (g_idx + 1) * group_ch; ++c)
                        for (int s = 0; s < spatial; ++s)
                            tmp[k++] = px[(b * channels + c) * spatial + s];
                    float mu, var;
                    mean_var(tmp, cnt, &mu, &var);
                    free(tmp);
                    store_stats_f(mean_stats, var_stats, (b * n_groups) + g_idx, mu, var);
                    float inv_std = 1.0f / sqrtf(var + eps);
                    k = 0;
                    for (int c = g_idx * group_ch; c < (g_idx + 1) * group_ch; ++c)
                        for (int s = 0; s < spatial; ++s) {
                            int idx = (b * channels + c) * spatial + s;
                            float g = gamma ? gamma[c] : 1.0f;
                            float bt = beta ? beta[c] : 0.0f;
                            py[idx] = g * (px[idx] - mu) * inv_std + bt;
                            (void)k;
                        }
                }
            return FB_STATUS_SUCCESS;
        }

        case FB_NORM_RMS:
            /* Per-sample RMS norm */
            for (int b = 0; b < batch_size; ++b) {
                int n = channels * spatial;
                double ss = 0.0;
                for (int i = 0; i < n; ++i)
                    ss += (double)px[b * n + i] * px[b * n + i];
                float inv_rms = 1.0f / sqrtf((float)(ss / n) + eps);
                for (int i = 0; i < n; ++i) {
                    float g = gamma ? gamma[i] : 1.0f;
                    py[b * n + i] = g * px[b * n + i] * inv_rms;
                }
            }
            return FB_STATUS_SUCCESS;

        case FB_NORM_L1: {
            float norm = 0.0f;
            for (int i = 0; i < total; ++i)
                norm += fabsf(px[i]);
            if (norm == 0.0f)
                norm = 1.0f;
            for (int i = 0; i < total; ++i)
                py[i] = px[i] / norm;
            return FB_STATUS_SUCCESS;
        }
        case FB_NORM_L2: {
            double ss = 0.0;
            for (int i = 0; i < total; ++i)
                ss += (double)px[i] * px[i];
            float norm = sqrtf((float)ss);
            if (norm == 0.0f)
                norm = 1.0f;
            for (int i = 0; i < total; ++i)
                py[i] = px[i] / norm;
            return FB_STATUS_SUCCESS;
        }
        case FB_NORM_MAX: {
            float mx = 0.0f;
            for (int i = 0; i < total; ++i)
                if (fabsf(px[i]) > mx)
                    mx = fabsf(px[i]);
            if (mx == 0.0f)
                mx = 1.0f;
            for (int i = 0; i < total; ++i)
                py[i] = px[i] / mx;
            return FB_STATUS_SUCCESS;
        }
        case FB_NORM_MINMAX: {
            float mn = px[0], mx = px[0];
            for (int i = 1; i < total; ++i) {
                if (px[i] < mn)
                    mn = px[i];
                if (px[i] > mx)
                    mx = px[i];
            }
            float range = mx - mn;
            if (range == 0.0f)
                range = 1.0f;
            for (int i = 0; i < total; ++i)
                py[i] = (px[i] - mn) / range;
            return FB_STATUS_SUCCESS;
        }
        case FB_NORM_ZSCORE: {
            float mu, var;
            mean_var(px, total, &mu, &var);
            store_stats_f(mean_stats, var_stats, 0, mu, var);
            float inv_std = 1.0f / sqrtf(var + eps);
            for (int i = 0; i < total; ++i)
                py[i] = (px[i] - mu) * inv_std;
            return FB_STATUS_SUCCESS;
        }
        default:
            return FB_STATUS_NOT_SUPPORTED;
        }
    }

    /* ------------------------------------------------------------------ */
    /* FP64 */
    {
        const double *px = (const double *)x;
        double *py = (double *)y;
        const double *gamma = (const double *)gamma_ptr;
        const double *beta = (const double *)beta_ptr;
        double *mean_stats = (double *)mean_out;
        double *var_stats = (double *)var_out;

        switch (norm_type) {
        case FB_NORM_BATCH:
            for (int c = 0; c < channels; ++c) {
                double mu;
                double var;
                int cnt = batch_size * spatial;
                double *tmp = (double *)malloc((size_t)cnt * sizeof(double));
                if (!tmp)
                    return FB_STATUS_ALLOC_FAILED;
                int k = 0;
                for (int b = 0; b < batch_size; ++b)
                    for (int s = 0; s < spatial; ++s)
                        tmp[k++] = px[(b * channels + c) * spatial + s];
                mean_var_d(tmp, cnt, &mu, &var);
                free(tmp);
                store_stats_d(mean_stats, var_stats, c, mu, var);
                double inv_std = 1.0 / sqrt(var + eps);
                double g = gamma ? gamma[c] : 1.0;
                double bt = beta ? beta[c] : 0.0;
                for (int b = 0; b < batch_size; ++b)
                    for (int s = 0; s < spatial; ++s) {
                        int idx = (b * channels + c) * spatial + s;
                        py[idx] = g * (px[idx] - mu) * inv_std + bt;
                    }
            }
            return FB_STATUS_SUCCESS;
        case FB_NORM_LAYER:
            for (int b = 0; b < batch_size; ++b) {
                int n = channels * spatial;
                double mu, var;
                mean_var_d(px + b * n, n, &mu, &var);
                store_stats_d(mean_stats, var_stats, b, mu, var);
                double inv_std = 1.0 / sqrt(var + eps);
                for (int i = 0; i < n; ++i) {
                    int idx = b * n + i;
                    double g = gamma ? gamma[i] : 1.0;
                    double bt = beta ? beta[i] : 0.0;
                    py[idx] = g * (px[idx] - mu) * inv_std + bt;
                }
            }
            return FB_STATUS_SUCCESS;
        case FB_NORM_INSTANCE:
            for (int b = 0; b < batch_size; ++b)
                for (int c = 0; c < channels; ++c) {
                    double mu;
                    double var;
                    const double *xbc = px + (b * channels + c) * spatial;
                    double *ybc = py + (b * channels + c) * spatial;
                    mean_var_d(xbc, spatial, &mu, &var);
                    store_stats_d(mean_stats, var_stats, (b * channels) + c, mu, var);
                    double inv_std = 1.0 / sqrt(var + eps);
                    double g = gamma ? gamma[c] : 1.0;
                    double bt = beta ? beta[c] : 0.0;
                    for (int s = 0; s < spatial; ++s)
                        ybc[s] = g * (xbc[s] - mu) * inv_std + bt;
                }
            return FB_STATUS_SUCCESS;
        case FB_NORM_GROUP: {
            int group_ch = channels / n_groups;
            for (int b = 0; b < batch_size; ++b)
                for (int g_idx = 0; g_idx < n_groups; ++g_idx) {
                    int cnt = group_ch * spatial;
                    double *tmp = (double *)malloc((size_t)cnt * sizeof(double));
                    if (!tmp)
                        return FB_STATUS_ALLOC_FAILED;
                    int k = 0;
                    for (int c = g_idx * group_ch; c < (g_idx + 1) * group_ch; ++c)
                        for (int s = 0; s < spatial; ++s)
                            tmp[k++] = px[(b * channels + c) * spatial + s];
                    double mu;
                    double var;
                    mean_var_d(tmp, cnt, &mu, &var);
                    free(tmp);
                    store_stats_d(mean_stats, var_stats, (b * n_groups) + g_idx, mu, var);
                    double inv_std = 1.0 / sqrt(var + eps);
                    for (int c = g_idx * group_ch; c < (g_idx + 1) * group_ch; ++c)
                        for (int s = 0; s < spatial; ++s) {
                            int idx = (b * channels + c) * spatial + s;
                            double g = gamma ? gamma[c] : 1.0;
                            double bt = beta ? beta[c] : 0.0;
                            py[idx] = g * (px[idx] - mu) * inv_std + bt;
                        }
                }
            return FB_STATUS_SUCCESS;
        }
        case FB_NORM_RMS:
            for (int b = 0; b < batch_size; ++b) {
                int n = channels * spatial;
                double ss = 0.0;
                for (int i = 0; i < n; ++i)
                    ss += px[b * n + i] * px[b * n + i];
                double inv_rms = 1.0 / sqrt(ss / n + eps);
                for (int i = 0; i < n; ++i) {
                    double g = gamma ? gamma[i] : 1.0;
                    py[b * n + i] = g * px[b * n + i] * inv_rms;
                }
            }
            return FB_STATUS_SUCCESS;
        case FB_NORM_L1: {
            double norm = 0.0;
            for (int i = 0; i < total; ++i)
                norm += fabs(px[i]);
            if (norm == 0.0)
                norm = 1.0;
            for (int i = 0; i < total; ++i)
                py[i] = px[i] / norm;
            return FB_STATUS_SUCCESS;
        }
        case FB_NORM_ZSCORE: {
            double mu, var;
            mean_var_d(px, total, &mu, &var);
            store_stats_d(mean_stats, var_stats, 0, mu, var);
            double inv_std = 1.0 / sqrt(var + eps);
            for (int i = 0; i < total; ++i)
                py[i] = (px[i] - mu) * inv_std;
            return FB_STATUS_SUCCESS;
        }
        case FB_NORM_L2: {
            double ss = 0.0;
            for (int i = 0; i < total; ++i)
                ss += px[i] * px[i];
            double norm = sqrt(ss);
            if (norm == 0.0)
                norm = 1.0;
            for (int i = 0; i < total; ++i)
                py[i] = px[i] / norm;
            return FB_STATUS_SUCCESS;
        }
        case FB_NORM_MAX: {
            double mx = 0.0;
            for (int i = 0; i < total; ++i)
                if (fabs(px[i]) > mx)
                    mx = fabs(px[i]);
            if (mx == 0.0)
                mx = 1.0;
            for (int i = 0; i < total; ++i)
                py[i] = px[i] / mx;
            return FB_STATUS_SUCCESS;
        }
        case FB_NORM_MINMAX: {
            double mn = px[0], mx = px[0];
            for (int i = 1; i < total; ++i) {
                if (px[i] < mn)
                    mn = px[i];
                if (px[i] > mx)
                    mx = px[i];
            }
            double range = mx - mn;
            if (range == 0.0)
                range = 1.0;
            for (int i = 0; i < total; ++i)
                py[i] = (px[i] - mn) / range;
            return FB_STATUS_SUCCESS;
        }
        default:
            return FB_STATUS_NOT_SUPPORTED;
        }
    }
}
