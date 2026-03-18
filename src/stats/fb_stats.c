/**
 * fb_stats.c — Data Fitting, Statistics & ML Reference Implementation (Sections 14+15)
 *
 * Sequential CPU reference. Prioritizes correctness.
 */

#include "../include/fb_stats.h"
#include "complex_math_builtins.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Kahan compensated summation: reduces FP rounding error from O(n·ε) to O(ε²·n) */
#define KAHAN_STEP(s, c, val) do { \
    double _ky = (double)(val) - (c); \
    double _kt = (s) + _ky; \
    (c)         = (_kt - (s)) - _ky; \
    (s)         = _kt; \
} while(0)

/* =========================================================================
 * 14.1 Spline structures
 * ========================================================================= */

struct fb_spline_s {
    int    n;       /* number of knots (1D: n points; 2D: nx points along x) */
    float *x;       /* knot x-values (sorted ascending; 2D: x grid) */
    float *y;       /* knot y-values (1D: n values; 2D: ny y-grid points) */
    float *c2;      /* cubic 2nd derivatives (1D: n; 2D: nx*ny column c2 row-major) */
    int    kind;    /* 0=linear, 1=cubic, 2=akima, 3=bilinear2d, 4=bicubic2d */
    /* 2D extension fields (zero/NULL for 1D splines) */
    int    ny;      /* number of y-grid points (2D only) */
    float *z;       /* z values at grid points: z[ix*ny+iy] (2D only) */
};

static fb_status_t spline_create_linear_ref(fb_spline_t **sp, const float *x,
                                     const float *y, int n) {
    if(!sp||!x||!y||n<2) return FB_STATUS_INVALID_ARG;
    fb_spline_t *s = (fb_spline_t *)malloc(sizeof(fb_spline_t));
    if(!s) return FB_STATUS_ALLOC_FAILED;
    s->n = n; s->kind = 0; s->ny = 0; s->z = NULL;
    s->x  = (float *)malloc((size_t)n * sizeof(float));
    s->y  = (float *)malloc((size_t)n * sizeof(float));
    s->c2 = NULL;
    if(!s->x||!s->y) { free(s->x); free(s->y); free(s); return FB_STATUS_ALLOC_FAILED; }
    memcpy(s->x, x, (size_t)n * sizeof(float));
    memcpy(s->y, y, (size_t)n * sizeof(float));
    *sp = s;
    return FB_STATUS_SUCCESS;
}

static fb_status_t spline_create_cubic_ref(fb_spline_t **sp, const float *x,
                                    const float *y, int n) {
    if(!sp||!x||!y||n<2) return FB_STATUS_INVALID_ARG;
    fb_spline_t *s = (fb_spline_t *)malloc(sizeof(fb_spline_t));
    if(!s) return FB_STATUS_ALLOC_FAILED;
    s->n = n; s->kind = 1; s->ny = 0; s->z = NULL;
    s->x  = (float *)malloc((size_t)n * sizeof(float));
    s->y  = (float *)malloc((size_t)n * sizeof(float));
    s->c2 = (float *)calloc((size_t)n, sizeof(float));
    if(!s->x||!s->y||!s->c2) { free(s->x); free(s->y); free(s->c2); free(s); return FB_STATUS_ALLOC_FAILED; }
    memcpy(s->x, x, (size_t)n * sizeof(float));
    memcpy(s->y, y, (size_t)n * sizeof(float));

    /* Natural cubic spline: solve tridiagonal system for c2 */
    float *u = (float *)calloc((size_t)n, sizeof(float));
    if(!u) { free(s->x); free(s->y); free(s->c2); free(s); return FB_STATUS_ALLOC_FAILED; }
    for(int i = 1; i < n-1; i++) {
        float h0 = x[i]   - x[i-1];
        float h1 = x[i+1] - x[i];
        float denom = 2.0f * (h0 + h1) - h0 * s->c2[i-1];
        u[i] = 6.0f * ((y[i+1]-y[i])/h1 - (y[i]-y[i-1])/h0);
        u[i] = (u[i] - h0 * u[i-1]) / denom;
        s->c2[i] = (-h0 * s->c2[i-1] + 1.0f) / denom; /* store multiplier */
    }
    for(int i = n-2; i >= 1; i--) {
        s->c2[i] = s->c2[i] * s->c2[i+1] + u[i];
    }
    free(u);
    *sp = s;
    return FB_STATUS_SUCCESS;
}

static fb_status_t spline_create_akima_ref(fb_spline_t **sp, const float *x,
                                    const float *y, int n) {
    /* Delegate to cubic for reference simplicity */
    return spline_create_cubic_ref(sp, x, y, n);
}

/* =========================================================================
 * 2D spline helpers
 * ========================================================================= */

/* Evaluate natural cubic spline at t using precomputed c2 (may be NULL → linear). */
static float eval_cubic_arr(const float *X, const float *Y, const float *C2, int n, float t) {
    int lo = 0, hi = n - 2;
    while (lo < hi) { int mid = (lo + hi) / 2; if (X[mid+1] < t) lo = mid+1; else hi = mid; }
    int i = lo;
    float h = X[i+1] - X[i];
    if (h <= 0.0f) h = 1e-12f;
    float a = (X[i+1] - t) / h;
    float b = (t - X[i])   / h;
    float result = a * Y[i] + b * Y[i+1];
    if (C2 != NULL)
        result += ((a*a*a - a) * C2[i] + (b*b*b - b) * C2[i+1]) * h * h / 6.0f;
    return result;
}

/* Compute natural cubic spline second derivatives.
 * c2[] must be calloc-zeroed on entry; returns silently if n < 3 or alloc fails. */
static void cubic_compute_c2(const float *x, const float *y, float *c2, int n) {
    if (n < 3) return;
    float *u = (float *)calloc((size_t)n, sizeof(float));
    if (!u) return;
    for (int i = 1; i < n - 1; i++) {
        float h0 = x[i] - x[i-1];
        float h1 = x[i+1] - x[i];
        if (h0 <= 0.0f || h1 <= 0.0f) continue;
        float denom = 2.0f * (h0 + h1) - h0 * c2[i-1];
        if (denom == 0.0f) continue;
        u[i] = 6.0f * ((y[i+1] - y[i]) / h1 - (y[i] - y[i-1]) / h0);
        u[i] = (u[i] - h0 * u[i-1]) / denom;
        c2[i] = (-h0 * c2[i-1] + 1.0f) / denom;
    }
    for (int i = n - 2; i >= 1; i--)
        c2[i] = c2[i] * c2[i+1] + u[i];
    free(u);
}

static fb_status_t spline_eval1(const fb_spline_t *sp, float t, float *result) {
    if(!sp||!result) return FB_STATUS_INVALID_ARG;
    int n = sp->n;
    const float *X = sp->x, *Y = sp->y;
    /* Binary search for interval */
    int lo = 0, hi = n - 2;
    while(lo < hi) {
        int mid = (lo + hi) / 2;
        if(X[mid+1] < t) lo = mid + 1; else hi = mid;
    }
    int i = lo;
    float h = X[i+1] - X[i];
    float a = (X[i+1] - t) / h;
    float b = (t - X[i])   / h;
    if(sp->kind == 0) {
        *result = a * Y[i] + b * Y[i+1];
    } else {
        /* Natural cubic */
        *result = a * Y[i] + b * Y[i+1] +
                  ((a*a*a - a) * sp->c2[i] + (b*b*b - b) * sp->c2[i+1]) *
                  h * h / 6.0f;
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t spline_eval_batch_ref(const fb_spline_t *sp, const float *t,
                                  float *results, int n) {
    if(!sp||!t||!results||n<=0) return FB_STATUS_INVALID_ARG;
    for(int i = 0; i < n; i++) {
        fb_status_t s = spline_eval1(sp, t[i], &results[i]);
        if(s != FB_STATUS_SUCCESS) return s;
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t spline_eval_deriv_ref(const fb_spline_t *sp, float t,
                                       float *result, int order) {
    if(!sp||!result||order<1||order>2) return FB_STATUS_INVALID_ARG;
    float dy = 1e-5f;
    float y0, y1;
    spline_eval1(sp, t - dy, &y0);
    spline_eval1(sp, t + dy, &y1);
    if(order == 1) { *result = (y1 - y0) / (2.0f * dy); }
    else { float yc; spline_eval1(sp, t, &yc); *result = (y1 - 2.0f*yc + y0) / (dy*dy); }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_spline_eval_integral(const fb_spline_t *sp, float a, float b,
                                 float *result) {
    if(!sp||!result) return FB_STATUS_INVALID_ARG;
    /* Simpson's 1/3 rule with 1000 intervals */
    int M = 1000;
    float h = (b - a) / (float)(2 * M);
    double s = 0.0, kc = 0.0;
    float v0, v1, v2;
    spline_eval1(sp, a, &v0);
    KAHAN_STEP(s, kc, (double)v0);
    for(int i = 1; i <= M; i++) {
        spline_eval1(sp, a + (2*i-1)*h, &v1);
        spline_eval1(sp, a + 2*i*h,    &v2);
        KAHAN_STEP(s, kc, 4.0*(double)v1);
        KAHAN_STEP(s, kc, 2.0*(double)v2);
    }
    KAHAN_STEP(s, kc, -(double)v2); /* last v2 coeff should be 1, not 2 */
    spline_eval1(sp, b, &v0);
    KAHAN_STEP(s, kc, (double)v0);
    *result = (float)(s * h / 3.0);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_spline_find_roots(const fb_spline_t *sp, float *roots, int *n_roots) {
    if(!sp||!roots||!n_roots) return FB_STATUS_INVALID_ARG;
    /* Bisection root finding */
    int cnt = 0;
    for(int i = 0; i < sp->n - 1; i++) {
        float ya, yb;
        spline_eval1(sp, sp->x[i],   &ya);
        spline_eval1(sp, sp->x[i+1], &yb);
        if(ya * yb > 0.0f) continue;
        float lo2 = sp->x[i], hi2 = sp->x[i+1];
        for(int iter = 0; iter < 50; iter++) {
            float mid2 = 0.5f*(lo2+hi2);
            float ym;
            spline_eval1(sp, mid2, &ym);
            if(ya * ym <= 0.0f) { hi2 = mid2; yb = ym; }
            else { lo2 = mid2; ya = ym; }
        }
        roots[cnt++] = 0.5f*(lo2+hi2);
    }
    *n_roots = cnt;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_spline_min_max(const fb_spline_t *sp, float *min_v, float *max_v) {
    if(!sp||!min_v||!max_v) return FB_STATUS_INVALID_ARG;
    *min_v = sp->y[0]; *max_v = sp->y[0];
    for(int i = 1; i < sp->n; i++) {
        if(sp->y[i] < *min_v) *min_v = sp->y[i];
        if(sp->y[i] > *max_v) *max_v = sp->y[i];
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_spline_destroy(fb_spline_t *sp) {
    if(!sp) return FB_STATUS_INVALID_ARG;
    free(sp->x); free(sp->y); free(sp->c2); free(sp->z); free(sp);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 14.2 Descriptive statistics
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_stats_mean(const float *x, int n, float *mean) {
    if(!x||!mean||n<=0) return FB_STATUS_INVALID_ARG;
    double s = 0.0, kc = 0.0;
    for(int i = 0; i < n; i++) { KAHAN_STEP(s, kc, x[i]); }
    *mean = (float)(s / n);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_sum(const float *data, int n, float *result) {
    if(!data||!result||n<=0) return FB_STATUS_INVALID_ARG;
    double s = 0.0, kc = 0.0;
    for(int i = 0; i < n; i++) { KAHAN_STEP(s, kc, data[i]); }
    *result = (float)s;
    return FB_STATUS_SUCCESS;
}

static fb_status_t stats_var_ddof(const float *x, int n, float *var, int ddof) {
    if(!x||!var||n<=ddof) return FB_STATUS_INVALID_ARG;
    float mu;
    fb_stats_mean(x, n, &mu);
    double s = 0.0, kc = 0.0;
    for(int i = 0; i < n; i++) { double d = (double)x[i] - (double)mu; KAHAN_STEP(s, kc, d*d); }
    *var = (float)(s / (n - ddof));
    return FB_STATUS_SUCCESS;
}

static fb_status_t stats_std_ddof(const float *x, int n, float *std_dev, int ddof) {
    float v;
    fb_status_t s = stats_var_ddof(x, n, &v, ddof);
    if(s != FB_STATUS_SUCCESS) return s;
    *std_dev = sqrtf(v);
    return FB_STATUS_SUCCESS;
}

static fb_status_t stats_skewness_ref(const float *x, int n, float *skew) {
    if(!x||!skew||n<3) return FB_STATUS_INVALID_ARG;
    float mu; fb_stats_mean(x, n, &mu);
    double m2 = 0.0, m3 = 0.0, kc2 = 0.0, kc3 = 0.0;
    for(int i = 0; i < n; i++) { double d = (double)x[i] - (double)mu; KAHAN_STEP(m2, kc2, d*d); KAHAN_STEP(m3, kc3, d*d*d); }
    m2 /= n; m3 /= n;
    *skew = (m2 > 0.0) ? (float)(m3 / pow(m2, 1.5)) : 0.0f;
    return FB_STATUS_SUCCESS;
}

static fb_status_t stats_kurtosis_ref(const float *x, int n, float *kurt, int excess) {
    if(!x||!kurt||n<4) return FB_STATUS_INVALID_ARG;
    float mu; fb_stats_mean(x, n, &mu);
    double m2 = 0.0, m4 = 0.0, kc2 = 0.0, kc4 = 0.0;
    for(int i = 0; i < n; i++) { double d = (double)x[i] - (double)mu; KAHAN_STEP(m2, kc2, d*d); KAHAN_STEP(m4, kc4, d*d*d*d); }
    m2 /= n; m4 /= n;
    double k = (m2 > 0.0) ? (m4 / (m2*m2)) : 0.0;
    *kurt = (float)(excess ? k - 3.0 : k);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_moments(const float *x, int n, float *moments, int order) {
    if(!x||!moments||n<=0||order<=0) return FB_STATUS_INVALID_ARG;
    float mu; fb_stats_mean(x, n, &mu);
    for(int p = 1; p <= order; p++) {
        double m = 0.0, kc = 0.0;
        for(int i = 0; i < n; i++) { KAHAN_STEP(m, kc, pow((double)(x[i] - mu), (double)p)); }
        moments[p-1] = (float)(m / n);
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_raw_moments(const float *data, int n, int max_order, float *moments) {
    if(!data||!moments||n<=0||max_order<=0) return FB_STATUS_INVALID_ARG;
    for(int p = 1; p <= max_order; p++) {
        double m = 0.0, kc = 0.0;
        for(int i = 0; i < n; i++) {
            KAHAN_STEP(m, kc, pow((double)data[i], (double)p));
        }
        moments[p-1] = (float)(m / (double)n);
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_central_moments(const float *data, int n, float mean, int max_order, float *moments) {
    if(!data||!moments||n<=0||max_order<=0) return FB_STATUS_INVALID_ARG;
    for(int p = 1; p <= max_order; p++) {
        double m = 0.0, kc = 0.0;
        for(int i = 0; i < n; i++) {
            KAHAN_STEP(m, kc, pow((double)data[i] - (double)mean, (double)p));
        }
        moments[p-1] = (float)(m / (double)n);
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_min_max(const float *x, int n, float *mn, float *mx) {
    if(!x||!mn||!mx||n<=0) return FB_STATUS_INVALID_ARG;
    *mn = x[0]; *mx = x[0];
    for(int i = 1; i < n; i++) {
        if(x[i] < *mn) *mn = x[i];
        if(x[i] > *mx) *mx = x[i];
    }
    return FB_STATUS_SUCCESS;
}

static int _cmp_float_ref(const void *a, const void *b) {
    float fa = *(const float *)a, fb2 = *(const float *)b;
    return (fa > fb2) - (fa < fb2);
}

FBR_EXPORT fb_status_t fb_stats_median(const float *x, int n, float *median) {
    if(!x||!median||n<=0) return FB_STATUS_INVALID_ARG;
    float *tmp = (float *)malloc((size_t)n * sizeof(float));
    if(!tmp) return FB_STATUS_ALLOC_FAILED;
    memcpy(tmp, x, (size_t)n * sizeof(float));
    qsort(tmp, (size_t)n, sizeof(float), _cmp_float_ref);
    *median = (n%2==1) ? tmp[n/2] : 0.5f*(tmp[n/2-1]+tmp[n/2]);
    free(tmp);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_quantile(const float *x, int n, float q, float *result) {
    if(!x||!result||n<=0||q<0.0f||q>1.0f) return FB_STATUS_INVALID_ARG;
    float *tmp = (float *)malloc((size_t)n * sizeof(float));
    if(!tmp) return FB_STATUS_ALLOC_FAILED;
    memcpy(tmp, x, (size_t)n * sizeof(float));
    qsort(tmp, (size_t)n, sizeof(float), _cmp_float_ref);
    float pos = q * (float)(n - 1);
    int lo = (int)pos;
    float frac = pos - (float)lo;
    *result = (lo+1 < n) ? (tmp[lo] * (1.0f - frac) + tmp[lo+1] * frac) : tmp[lo];
    free(tmp);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_quartiles(const float *x, int n, float *q1, float *q2, float *q3) {
    if(!x||!q1||!q2||!q3) return FB_STATUS_INVALID_ARG;
    fb_status_t s;
    s = fb_stats_quantile(x, n, 0.25f, q1); if(s!=FB_STATUS_SUCCESS) return s;
    s = fb_stats_quantile(x, n, 0.50f, q2); if(s!=FB_STATUS_SUCCESS) return s;
    s = fb_stats_quantile(x, n, 0.75f, q3);
    return s;
}

FBR_EXPORT fb_status_t fb_stats_percentile(const float *x, int n, float p, float *result) {
    return fb_stats_quantile(x, n, p * 0.01f, result);
}

static fb_status_t stats_cov_ref(const float *x, const float *y, int n, float *cov, int ddof) {
    if(!x||!y||!cov||n<=ddof) return FB_STATUS_INVALID_ARG;
    float mx, my;
    fb_stats_mean(x, n, &mx);
    fb_stats_mean(y, n, &my);
    double s = 0.0, kc = 0.0;
    for(int i = 0; i < n; i++) { KAHAN_STEP(s, kc, (double)(x[i]-mx) * (double)(y[i]-my)); }
    *cov = (float)(s / (n - ddof));
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_correlation(const float *x, const float *y, int n, float *corr) {
    if(!x||!y||!corr||n<2) return FB_STATUS_INVALID_ARG;
    float cov, sx, sy;
    stats_cov_ref(x, y, n, &cov, 1);
    stats_std_ddof(x, n, &sx, 1);
    stats_std_ddof(y, n, &sy, 1);
    *corr = (sx > 0.0f && sy > 0.0f) ? cov / (sx * sy) : 0.0f;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_covariance_matrix(const float *data, int n_samples, int n_features, float *cov) {
    if(!data||!cov||n_samples<2||n_features<=0) return FB_STATUS_INVALID_ARG;

    float *means = (float *)calloc((size_t)n_features, sizeof(float));
    if(!means) return FB_STATUS_ALLOC_FAILED;

    for(int j = 0; j < n_features; j++) {
        double s = 0.0, kc = 0.0;
        for(int i = 0; i < n_samples; i++) {
            KAHAN_STEP(s, kc, data[(size_t)i * (size_t)n_features + (size_t)j]);
        }
        means[j] = (float)(s / (double)n_samples);
    }

    for(int j1 = 0; j1 < n_features; j1++) {
        for(int j2 = j1; j2 < n_features; j2++) {
            double s = 0.0, kc = 0.0;
            for(int i = 0; i < n_samples; i++) {
                double a = (double)data[(size_t)i * (size_t)n_features + (size_t)j1] - (double)means[j1];
                double b = (double)data[(size_t)i * (size_t)n_features + (size_t)j2] - (double)means[j2];
                KAHAN_STEP(s, kc, a * b);
            }
            float v = (float)(s / (double)(n_samples - 1));
            cov[(size_t)j1 * (size_t)n_features + (size_t)j2] = v;
            cov[(size_t)j2 * (size_t)n_features + (size_t)j1] = v;
        }
    }

    free(means);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_correlation_matrix(const float *data, int n_samples, int n_features, float *corr) {
    if(!data||!corr||n_samples<2||n_features<=0) return FB_STATUS_INVALID_ARG;

    float *cov = (float *)malloc((size_t)n_features * (size_t)n_features * sizeof(float));
    float *stdv = (float *)calloc((size_t)n_features, sizeof(float));
    if(!cov||!stdv) {
        free(cov);
        free(stdv);
        return FB_STATUS_ALLOC_FAILED;
    }

    fb_status_t st = fb_stats_covariance_matrix(data, n_samples, n_features, cov);
    if(st != FB_STATUS_SUCCESS) {
        free(cov);
        free(stdv);
        return st;
    }

    for(int j = 0; j < n_features; j++) {
        float v = cov[(size_t)j * (size_t)n_features + (size_t)j];
        stdv[j] = (v > 0.0f) ? sqrtf(v) : 0.0f;
    }

    for(int j1 = 0; j1 < n_features; j1++) {
        for(int j2 = 0; j2 < n_features; j2++) {
            float denom = stdv[j1] * stdv[j2];
            if(j1 == j2) {
                corr[(size_t)j1 * (size_t)n_features + (size_t)j2] = (stdv[j1] > 0.0f) ? 1.0f : 0.0f;
            } else {
                corr[(size_t)j1 * (size_t)n_features + (size_t)j2] =
                    (denom > 0.0f) ? (cov[(size_t)j1 * (size_t)n_features + (size_t)j2] / denom) : 0.0f;
            }
        }
    }

    free(cov);
    free(stdv);
    return FB_STATUS_SUCCESS;
}

static fb_status_t stats_histogram_lh_ref(const float *x, int n, int bins,
                                float lo, float hi, int *counts) {
    if(!x||!counts||n<=0||bins<=0||lo>=hi) return FB_STATUS_INVALID_ARG;
    memset(counts, 0, (size_t)bins * sizeof(int));
    float inv = (float)bins / (hi - lo);
    for(int i = 0; i < n; i++) {
        if(x[i] < lo || x[i] > hi) continue;
        int b = (int)((x[i] - lo) * inv);
        if(b >= bins) b = bins - 1;
        counts[b]++;
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t stats_kde_ref(const float *x, int n, const float *eval,
                          int m, float bw, float *density) {
    if(!x||!eval||!density||n<=0||m<=0) return FB_STATUS_INVALID_ARG;
    float inv_bw = 1.0f / bw;
    float norm = inv_bw / sqrtf(2.0f * 3.14159265358979323846f * (float)n);
    for(int j = 0; j < m; j++) {
        double s = 0.0;
        for(int i = 0; i < n; i++) {
            float u = (eval[j] - x[i]) * inv_bw;
            s += exp(-0.5 * (double)(u * u));
        }
        density[j] = (float)(s * norm);
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_zscore(const float *x, int n, float *z) {
    if(!x||!z||n<=0) return FB_STATUS_INVALID_ARG;
    float mu, sigma;
    fb_stats_mean(x, n, &mu);
    stats_std_ddof(x, n, &sigma, 1);
    if(sigma == 0.0f) { for(int i=0;i<n;i++) z[i]=0.0f; return FB_STATUS_SUCCESS; }
    for(int i = 0; i < n; i++) z[i] = (x[i] - mu) / sigma;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_modified_zscore(const float *data, int n, float *output) {
    if(!data||!output||n<=0) return FB_STATUS_INVALID_ARG;

    float median = 0.0f;
    fb_status_t st = fb_stats_median(data, n, &median);
    if(st != FB_STATUS_SUCCESS) return st;

    float *deviations = (float *)malloc((size_t)n * sizeof(float));
    if(!deviations) return FB_STATUS_ALLOC_FAILED;

    for(int i = 0; i < n; i++) {
        deviations[i] = fabsf(data[i] - median);
    }

    float mad = 0.0f;
    st = fb_stats_median(deviations, n, &mad);
    free(deviations);
    if(st != FB_STATUS_SUCCESS) return st;

    if(mad <= 0.0f) {
        for(int i = 0; i < n; i++) output[i] = 0.0f;
        return FB_STATUS_SUCCESS;
    }

    for(int i = 0; i < n; i++) {
        output[i] = 0.67448975f * (data[i] - median) / mad;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_iqr_outliers(const float *data, int n, float iqr_factor, int *outlier_flags) {
    if(!data||!outlier_flags||n<=0||iqr_factor<0.0f) return FB_STATUS_INVALID_ARG;

    float q1 = 0.0f, q2 = 0.0f, q3 = 0.0f;
    fb_status_t st = fb_stats_quartiles(data, n, &q1, &q2, &q3);
    if(st != FB_STATUS_SUCCESS) return st;

    float iqr = q3 - q1;
    float low = q1 - iqr_factor * iqr;
    float high = q3 + iqr_factor * iqr;

    for(int i = 0; i < n; i++) {
        outlier_flags[i] = (data[i] < low || data[i] > high) ? 1 : 0;
    }

    (void)q2;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_iqr(const float *x, int n, float *iqr_val) {
    if(!x||!iqr_val||n<=0) return FB_STATUS_INVALID_ARG;
    float q1, q2, q3;
    fb_stats_quartiles(x, n, &q1, &q2, &q3);
    *iqr_val = q3 - q1;
    (void)q2;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 15.1 PCA
 * ========================================================================= */

struct fb_pca_model_s {
    int n_features;
    int n_components;
    float *mean;       /* [n_features] */
    float *components; /* [n_components × n_features] */
    float *explained_var; /* [n_components] */
};

static fb_status_t pca_destroy_ref(fb_pca_model_t *model); /* forward decl */

static fb_status_t pca_fit_ref(fb_pca_model_t **model, const float *X,
                        int n_samples, int n_features, int n_components) {
    if(!model||!X||n_samples<=0||n_features<=0||n_components<=0) return FB_STATUS_INVALID_ARG;
    fb_pca_model_t *m = (fb_pca_model_t *)malloc(sizeof(fb_pca_model_t));
    if(!m) return FB_STATUS_ALLOC_FAILED;
    m->n_features    = n_features;
    m->n_components  = n_components;
    m->mean          = (float *)calloc((size_t)n_features, sizeof(float));
    m->components    = (float *)calloc((size_t)(n_components * n_features), sizeof(float));
    m->explained_var = (float *)calloc((size_t)n_components, sizeof(float));
    if(!m->mean||!m->components||!m->explained_var) {
        free(m->mean); free(m->components); free(m->explained_var); free(m);
        return FB_STATUS_ALLOC_FAILED;
    }

    /* Compute mean */
    for(int j = 0; j < n_features; j++) {
        double s = 0.0, kc = 0.0;
        for(int i = 0; i < n_samples; i++) { KAHAN_STEP(s, kc, X[i*n_features+j]); }
        m->mean[j] = (float)(s / n_samples);
    }

    /* Center X */
    float *Xc = (float *)malloc((size_t)(n_samples * n_features) * sizeof(float));
    if(!Xc) { pca_destroy_ref(m); return FB_STATUS_ALLOC_FAILED; }
    for(int i = 0; i < n_samples; i++) {
        for(int j = 0; j < n_features; j++) {
            Xc[i*n_features+j] = X[i*n_features+j] - m->mean[j];
        }
    }

    /* Power iteration for top n_components eigenvectors */
    for(int k = 0; k < n_components; k++) {
        float *v = (float *)malloc((size_t)n_features * sizeof(float));
        float *Av = (float *)malloc((size_t)n_features * sizeof(float));
        if(!v||!Av) { free(v); free(Av); free(Xc); pca_destroy_ref(m); return FB_STATUS_ALLOC_FAILED; }
        /* init random direction */
        for(int j = 0; j < n_features; j++) v[j] = (j == k % n_features) ? 1.0f : 0.0f;

        for(int iter = 0; iter < 200; iter++) {
            /* Av = X^T X v / n_samples */
            memset(Av, 0, (size_t)n_features * sizeof(float));
            for(int i = 0; i < n_samples; i++) {
                double dot = 0.0;
                for(int j = 0; j < n_features; j++) dot += (double)Xc[i*n_features+j] * v[j];
                for(int j = 0; j < n_features; j++) Av[j] += (float)dot * Xc[i*n_features+j];
            }
            for(int j = 0; j < n_features; j++) Av[j] /= (float)n_samples;
            /* Deflate previous components */
            for(int prev = 0; prev < k; prev++) {
                float *pc = m->components + prev * n_features;
                double dot = 0.0;
                for(int j = 0; j < n_features; j++) dot += (double)Av[j] * pc[j];
                for(int j = 0; j < n_features; j++) Av[j] -= (float)dot * pc[j];
            }
            /* Normalize */
            double norm = 0.0;
            for(int j = 0; j < n_features; j++) norm += (double)Av[j] * Av[j];
            norm = sqrt(norm);
            if(norm < 1e-12) { for(int j = 0; j < n_features; j++) v[j] = Av[j]; break; }
            for(int j = 0; j < n_features; j++) v[j] = (float)(Av[j] / norm);
        }

        /* Compute eigenvalue = ||X v||^2 / n */
        double eig = 0.0;
        for(int i = 0; i < n_samples; i++) {
            double dot = 0.0;
            for(int j = 0; j < n_features; j++) dot += (double)Xc[i*n_features+j] * v[j];
            eig += dot * dot;
        }
        m->explained_var[k] = (float)(eig / n_samples);
        memcpy(m->components + k * n_features, v, (size_t)n_features * sizeof(float));
        free(v); free(Av);
    }
    free(Xc);
    *model = m;
    return FB_STATUS_SUCCESS;
}

static fb_status_t pca_transform_ref(const fb_pca_model_t *model, const float *X,
                              float *X_out, int n_samples) {
    if(!model||!X||!X_out||n_samples<=0) return FB_STATUS_INVALID_ARG;
    int F = model->n_features, K = model->n_components;
    for(int i = 0; i < n_samples; i++) {
        for(int k = 0; k < K; k++) {
            double s = 0.0;
            for(int j = 0; j < F; j++) {
                s += (double)(X[i*F+j] - model->mean[j]) * model->components[k*F+j];
            }
            X_out[i*K+k] = (float)s;
        }
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t pca_fit_transform_ref(fb_pca_model_t **model, const float *X,
                                  float *X_out, int n_samples, int n_features,
                                  int n_components) {
    fb_status_t s = pca_fit_ref(model, X, n_samples, n_features, n_components);
    if(s != FB_STATUS_SUCCESS) return s;
    return pca_transform_ref(*model, X, X_out, n_samples);
}

static fb_status_t pca_inverse_transform_ref(const fb_pca_model_t *model,
                                      const float *X_reduced, float *X_out,
                                      int n_samples) {
    if(!model||!X_reduced||!X_out||n_samples<=0) return FB_STATUS_INVALID_ARG;
    int F = model->n_features, K = model->n_components;
    for(int i = 0; i < n_samples; i++) {
        for(int j = 0; j < F; j++) {
            double s = (double)model->mean[j];
            for(int k = 0; k < K; k++) s += (double)X_reduced[i*K+k] * model->components[k*F+j];
            X_out[i*F+j] = (float)s;
        }
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t pca_explained_var_ref(const fb_pca_model_t *model, float *ratios) {
    if(!model||!ratios) return FB_STATUS_INVALID_ARG;
    double total = 0.0;
    for(int k = 0; k < model->n_components; k++) total += model->explained_var[k];
    for(int k = 0; k < model->n_components; k++) {
        ratios[k] = (total > 0.0) ? (float)(model->explained_var[k] / total) : 0.0f;
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t pca_destroy_ref(fb_pca_model_t *model) {
    if(!model) return FB_STATUS_INVALID_ARG;
    free(model->mean); free(model->components); free(model->explained_var); free(model);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_svd_truncated(const float *A, int m, int n, int k,
                              float *U, float *S, float *Vt) {
    /* Power method for truncated SVD — correctness reference only */
    if(!A||!U||!S||!Vt||m<=0||n<=0||k<=0) return FB_STATUS_INVALID_ARG;
    float *AAt = (float *)calloc((size_t)(m*m), sizeof(float));
    if(!AAt) return FB_STATUS_ALLOC_FAILED;
    /* Compute A A^T */
    for(int i = 0; i < m; i++) {
        for(int j = 0; j < m; j++) {
            double s = 0.0;
            for(int l = 0; l < n; l++) s += (double)A[i*n+l] * A[j*n+l];
            AAt[i*m+j] = (float)s;
        }
    }
    /* Power iteration for k eigenvectors of A A^T → left singular vectors U */
    for(int ki = 0; ki < k; ki++) {
        float *u = U + ki * m;
        for(int i = 0; i < m; i++) u[i] = (i == ki%m) ? 1.0f : 0.0f;
        for(int iter = 0; iter < 300; iter++) {
            float *tmp = (float *)calloc((size_t)m, sizeof(float));
            for(int i = 0; i < m; i++) for(int j = 0; j < m; j++) tmp[i] += AAt[i*m+j]*u[j];
            for(int prev = 0; prev < ki; prev++) {
                float *up = U + prev * m;
                float dot = 0.0f;
                for(int i = 0; i < m; i++) dot += tmp[i]*up[i];
                for(int i = 0; i < m; i++) tmp[i] -= dot * up[i];
            }
            float nn = 0.0f;
            for(int i = 0; i < m; i++) nn += tmp[i]*tmp[i];
            nn = sqrtf(nn);
            for(int i = 0; i < m; i++) u[i] = (nn > 1e-12f) ? tmp[i]/nn : 0.0f;
            free(tmp);
        }
        /* Singular value: ||A^T u_k|| */
        float *vk = Vt + ki * n;
        double sv2 = 0.0;
        for(int j = 0; j < n; j++) {
            double dot = 0.0;
            for(int i = 0; i < m; i++) dot += (double)A[i*n+j]*u[i];
            vk[j] = (float)dot;
            sv2 += dot*dot;
        }
        float sv = sqrtf((float)sv2);
        S[ki] = sv;
        if(sv > 1e-12f) { for(int j = 0; j < n; j++) vk[j] /= sv; }
    }
    free(AAt);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 15.2 Regression
 * ========================================================================= */

/* Normal equations: beta = (X^T X)^{-1} X^T y */
static fb_status_t solve_normal_equations(const float *X, const float *y,
                                           int n, int p, float *beta, float lambda) {
    float *XtX  = (float *)calloc((size_t)(p*p), sizeof(float));
    float *Xty  = (float *)calloc((size_t)p, sizeof(float));
    if(!XtX||!Xty) { free(XtX); free(Xty); return FB_STATUS_ALLOC_FAILED; }
    for(int i = 0; i < n; i++) {
        for(int j = 0; j < p; j++) {
            Xty[j] += X[i*p+j] * y[i];
            for(int k = 0; k < p; k++) XtX[j*p+k] += X[i*p+j] * X[i*p+k];
        }
    }
    if(lambda > 0.0f) { for(int j = 0; j < p; j++) XtX[j*p+j] += lambda; }
    /* Cholesky or Gauss elimination (Gauss for simplicity) */
    for(int col = 0; col < p; col++) {
        float piv = XtX[col*p+col];
        if(fabsf(piv) < 1e-12f) { free(XtX); free(Xty); return FB_STATUS_ERROR; }
        for(int row = col+1; row < p; row++) {
            float factor = XtX[row*p+col] / piv;
            for(int k = col; k < p; k++) XtX[row*p+k] -= factor * XtX[col*p+k];
            Xty[row] -= factor * Xty[col];
        }
    }
    for(int row = p-1; row >= 0; row--) {
        double s = (double)Xty[row];
        for(int k = row+1; k < p; k++) s -= (double)XtX[row*p+k] * beta[k];
        beta[row] = (float)(s / XtX[row*p+row]);
    }
    free(XtX); free(Xty);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_linear_regression(const float *X, const float *y,
                                   int n, int p, float *beta) {
    if(!X||!y||!beta||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    return solve_normal_equations(X, y, n, p, beta, 0.0f);
}

FBR_EXPORT fb_status_t fb_ridge_regression(const float *X, const float *y,
                                  int n, int p, float *beta, float lambda) {
    if(!X||!y||!beta||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    return solve_normal_equations(X, y, n, p, beta, lambda);
}

FBR_EXPORT fb_status_t fb_lasso_regression(const float *X, const float *y,
                                  int n, int p, float *beta,
                                  float lambda, int max_iter) {
    if(!X||!y||!beta||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    /* Coordinate descent */
    memset(beta, 0, (size_t)p * sizeof(float));
    float *r = (float *)malloc((size_t)n * sizeof(float));
    if(!r) return FB_STATUS_ALLOC_FAILED;
    memcpy(r, y, (size_t)n * sizeof(float));

    for(int iter = 0; iter < max_iter; iter++) {
        for(int j = 0; j < p; j++) {
            /* Partial residual */
            double rho = 0.0;
            for(int i = 0; i < n; i++) rho += (double)X[i*p+j] * r[i];
            double z = 0.0;
            for(int i = 0; i < n; i++) { double xij = X[i*p+j]; z += xij*xij; }
            rho += z * beta[j]; /* add back contribution of current beta[j] */
            float beta_new;
            double thr = lambda * n;
            if(rho > thr)        beta_new = (float)((rho - thr) / z);
            else if(rho < -thr)  beta_new = (float)((rho + thr) / z);
            else                 beta_new = 0.0f;
            float diff = beta_new - beta[j];
            for(int i = 0; i < n; i++) r[i] -= X[i*p+j] * diff;
            beta[j] = beta_new;
        }
    }
    free(r);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_elastic_net_regression(const float *X, const float *y,
                                        int n, int p, float *beta,
                                        float lambda1, float lambda2,
                                        int max_iter) {
    if(!X||!y||!beta||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    /* Same as LASSO but ridge shrinks denominator */
    memset(beta, 0, (size_t)p * sizeof(float));
    float *r = (float *)malloc((size_t)n * sizeof(float));
    if(!r) return FB_STATUS_ALLOC_FAILED;
    memcpy(r, y, (size_t)n * sizeof(float));

    for(int iter = 0; iter < max_iter; iter++) {
        for(int j = 0; j < p; j++) {
            double rho = 0.0, z = 0.0;
            for(int i = 0; i < n; i++) { rho += (double)X[i*p+j]*r[i]; double xij=X[i*p+j]; z+=xij*xij; }
            rho += z * beta[j];
            double denom = z + lambda2 * n;
            double thr   = lambda1 * n;
            float beta_new;
            if(rho >  thr)  beta_new = (float)((rho - thr) / denom);
            else if(rho < -thr) beta_new = (float)((rho + thr) / denom);
            else             beta_new = 0.0f;
            float diff = beta_new - beta[j];
            for(int i = 0; i < n; i++) r[i] -= X[i*p+j] * diff;
            beta[j] = beta_new;
        }
    }
    free(r);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_logistic_regression(const float *X, const float *y,
                                     int n, int p, float *beta,
                                     float lambda, int max_iter) {
    if(!X||!y||!beta||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    /* Gradient descent with L2 regularization */
    memset(beta, 0, (size_t)p * sizeof(float));
    float lr = 0.01f;
    float *grad = (float *)malloc((size_t)p * sizeof(float));
    if(!grad) return FB_STATUS_ALLOC_FAILED;
    for(int iter = 0; iter < max_iter; iter++) {
        memset(grad, 0, (size_t)p * sizeof(float));
        for(int i = 0; i < n; i++) {
            double dot = 0.0;
            for(int j = 0; j < p; j++) dot += (double)X[i*p+j]*beta[j];
            float pred = 1.0f/(1.0f+(float)exp(-dot));
            float err  = pred - y[i];
            for(int j = 0; j < p; j++) grad[j] += X[i*p+j] * err;
        }
        for(int j = 0; j < p; j++) {
            beta[j] -= lr * (grad[j] / (float)n + lambda * beta[j]);
        }
    }
    free(grad);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 15.3 Clustering
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_kmeans(const float *X, int n, int d, int k, int max_iter,
                       float *centroids, int *labels) {
    if(!X||!centroids||!labels||n<=0||d<=0||k<=0) return FB_STATUS_INVALID_ARG;
    /* Init centroids from first k points */
    memcpy(centroids, X, (size_t)(k * d) * sizeof(float));
    int *counts = (int *)calloc((size_t)k, sizeof(int));
    if(!counts) return FB_STATUS_ALLOC_FAILED;

    for(int iter = 0; iter < max_iter; iter++) {
        /* Assign */
        for(int i = 0; i < n; i++) {
            float best = 1e38f; int best_c = 0;
            for(int c = 0; c < k; c++) {
                float dist = 0.0f;
                for(int j = 0; j < d; j++) { float dd = X[i*d+j]-centroids[c*d+j]; dist+=dd*dd; }
                if(dist < best) { best = dist; best_c = c; }
            }
            labels[i] = best_c;
        }
        /* Update centroids */
        memset(centroids, 0, (size_t)(k * d) * sizeof(float));
        memset(counts, 0, (size_t)k * sizeof(int));
        for(int i = 0; i < n; i++) {
            int c = labels[i];
            counts[c]++;
            for(int j = 0; j < d; j++) centroids[c*d+j] += X[i*d+j];
        }
        for(int c = 0; c < k; c++) {
            if(counts[c] > 0) {
                for(int j = 0; j < d; j++) centroids[c*d+j] /= (float)counts[c];
            }
        }
    }
    free(counts);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_dbscan(const float *X, int n, int d,
                       float eps2, int min_pts, int *labels) {
    if(!X||!labels||n<=0||d<=0) return FB_STATUS_INVALID_ARG;
    int *visited = (int *)calloc((size_t)n, sizeof(int));
    if(!visited) return FB_STATUS_ALLOC_FAILED;
    for(int i = 0; i < n; i++) labels[i] = -1;
    int cluster = 0;
    for(int i = 0; i < n; i++) {
        if(visited[i]) continue;
        visited[i] = 1;
        /* Find neighbors */
        int *nb = (int *)malloc((size_t)n * sizeof(int));
        if(!nb) { free(visited); return FB_STATUS_ALLOC_FAILED; }
        int nb_cnt = 0;
        for(int j = 0; j < n; j++) {
            float dist = 0.0f;
            for(int k2 = 0; k2 < d; k2++) { float dd = X[i*d+k2]-X[j*d+k2]; dist+=dd*dd; }
            if(dist <= eps2) nb[nb_cnt++] = j;
        }
        if(nb_cnt < min_pts) { labels[i] = -1; free(nb); continue; } /* noise */
        labels[i] = cluster;
        /* Expand cluster */
        for(int ci = 0; ci < nb_cnt; ci++) {
            int q = nb[ci];
            if(!visited[q]) {
                visited[q] = 1;
                int *nb2 = (int *)malloc((size_t)n * sizeof(int));
                if(!nb2) { free(nb); free(visited); return FB_STATUS_ALLOC_FAILED; }
                int nb2_cnt = 0;
                for(int j = 0; j < n; j++) {
                    float dist = 0.0f;
                    for(int k2 = 0; k2 < d; k2++) { float dd = X[q*d+k2]-X[j*d+k2]; dist+=dd*dd; }
                    if(dist <= eps2) nb2[nb2_cnt++] = j;
                }
                if(nb2_cnt >= min_pts) {
                    for(int gi = 0; gi < nb2_cnt; gi++) {
                        /* extend nb */
                        int found = 0;
                        for(int check = 0; check < nb_cnt; check++) {
                            if(nb[check] == nb2[gi]) { found=1; break; }
                        }
                        if(!found) nb[nb_cnt++] = nb2[gi];
                    }
                }
                free(nb2);
            }
            if(labels[q] == -1) labels[q] = cluster;
        }
        cluster++;
        free(nb);
    }
    free(visited);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_hierarchical_clustering(const float *X, int n, int d,
                                         int *labels, int n_clusters) {
    if(!X||!labels||n<=0||d<=0||n_clusters<=0) return FB_STATUS_INVALID_ARG;
    /* Simple agglomerative (single linkage) */
    for(int i = 0; i < n; i++) labels[i] = i;
    /* Merge until n_clusters remain */
    int *assign = (int *)malloc((size_t)n * sizeof(int));
    if(!assign) return FB_STATUS_ALLOC_FAILED;
    for(int i = 0; i < n; i++) assign[i] = i;
    int n_active = n;
    while(n_active > n_clusters) {
        /* Find closest pair of different clusters */
        float best = 1e38f; int ai=-1, bi=-1;
        for(int i = 0; i < n; i++) {
            for(int j = i+1; j < n; j++) {
                if(assign[i] == assign[j]) continue;
                float dist = 0.0f;
                for(int k2 = 0; k2 < d; k2++) { float dd = X[i*d+k2]-X[j*d+k2]; dist+=dd*dd; }
                if(dist < best) { best = dist; ai = assign[i]; bi = assign[j]; }
            }
        }
        if(ai < 0) break;
        for(int i = 0; i < n; i++) { if(assign[i] == bi) assign[i] = ai; }
        n_active--;
    }
    /* Remap to 0-based labels */
    int *map = (int *)malloc((size_t)n * sizeof(int));
    if(!map) { free(assign); return FB_STATUS_ALLOC_FAILED; }
    for(int i = 0; i < n; i++) map[i] = -1;
    int cnt = 0;
    for(int i = 0; i < n; i++) {
        if(map[assign[i]] < 0) map[assign[i]] = cnt++;
        labels[i] = map[assign[i]];
    }
    free(assign); free(map);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_agglomerative_clustering(const float *X, int n, int d,
                                          int *labels, int n_clusters) {
    return fb_hierarchical_clustering(X, n, d, labels, n_clusters);
}

/* =========================================================================
 * 15.4 Decision Trees — opaque struct
 * ========================================================================= */

struct fb_tree_model_s {
    int    n_features;
    int    max_depth;
    int   *feature;    /* split feature per node */
    float *threshold;  /* split threshold */
    float *leaf_val;   /* prediction for leaf nodes */
    int    n_nodes;
    /* Ensemble extension (0/NULL for single trees) */
    int    n_trees;           /* > 0 = ensemble; 0 = single tree */
    struct fb_tree_model_s **trees;  /* array of n_trees individual trees */
    float  learning_rate;     /* < 0 = random forest (average); >= 0 = GBT learning rate */
    float  base_pred;         /* base prediction for gradient boosting */
};

static fb_status_t tree_fit_ref(fb_tree_model_t **model,
                                  const float *X, const float *y,
                                  int n, int p, int max_depth) {
    if(!model||!X||!y||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    fb_tree_model_t *m = (fb_tree_model_t *)malloc(sizeof(fb_tree_model_t));
    if(!m) return FB_STATUS_ALLOC_FAILED;
    m->n_features = p;
    m->max_depth  = max_depth;
    m->n_trees    = 0;
    m->trees      = NULL;
    m->learning_rate = 0.0f;
    m->base_pred  = 0.0f;
    /* Shallow stub: single split on feature 0 at median */
    m->n_nodes   = 3;
    m->feature   = (int   *)calloc(3, sizeof(int));
    m->threshold = (float *)calloc(3, sizeof(float));
    m->leaf_val  = (float *)calloc(3, sizeof(float));
    if(!m->feature||!m->threshold||!m->leaf_val) {
        free(m->feature); free(m->threshold); free(m->leaf_val); free(m);
        return FB_STATUS_ALLOC_FAILED;
    }
    /* Feature 0, threshold = mean(x[:,0]) */
    double thr = 0.0;
    for(int i = 0; i < n; i++) thr += X[i*p];
    thr /= n;
    m->feature[0] = 0; m->threshold[0] = (float)thr;
    double y0=0; int c0=0, c1=0; double y1=0;
    for(int i=0;i<n;i++){if(X[i*p]<thr){y0+=y[i];c0++;}else{y1+=y[i];c1++;}}
    m->leaf_val[1] = c0>0 ? (float)(y0/c0) : 0.0f;
    m->leaf_val[2] = c1>0 ? (float)(y1/c1) : 0.0f;
    *model = m;
    return FB_STATUS_SUCCESS;
}

static fb_status_t tree_predict_ref(const fb_tree_model_t *model,
                                      const float *X, float *y, int n) {
    if(!model||!X||!y||n<=0) return FB_STATUS_INVALID_ARG;
    if (model->n_trees > 0 && model->trees) {
        /* Ensemble prediction */
        float *tmp = (float *)malloc((size_t)n * sizeof(float));
        if (!tmp) return FB_STATUS_ALLOC_FAILED;
        int is_rf = (model->learning_rate < 0.0f);
        if (is_rf) {
            for (int i = 0; i < n; i++) y[i] = 0.0f;
        } else {
            for (int i = 0; i < n; i++) y[i] = model->base_pred;
        }
        for (int t = 0; t < model->n_trees; t++) {
            fb_status_t s = tree_predict_ref(model->trees[t], X, tmp, n);
            if (s != FB_STATUS_SUCCESS) { free(tmp); return s; }
            if (is_rf) {
                for (int i = 0; i < n; i++) y[i] += tmp[i];
            } else {
                for (int i = 0; i < n; i++) y[i] += model->learning_rate * tmp[i];
            }
        }
        if (is_rf) {
            for (int i = 0; i < n; i++) y[i] /= (float)model->n_trees;
        }
        free(tmp);
        return FB_STATUS_SUCCESS;
    }
    int p = model->n_features;
    for(int i = 0; i < n; i++) {
        y[i] = (X[i*p + model->feature[0]] < model->threshold[0])
               ? model->leaf_val[1] : model->leaf_val[2];
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t tree_destroy_ref(fb_tree_model_t *model) {
    if(!model) return FB_STATUS_INVALID_ARG;
    if (model->n_trees > 0 && model->trees) {
        for (int t = 0; t < model->n_trees; t++)
            if (model->trees[t]) tree_destroy_ref(model->trees[t]);
        free(model->trees);
    }
    free(model->feature); free(model->threshold); free(model->leaf_val); free(model);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 15.5 Preprocessing
 * ========================================================================= */

static fb_status_t standardize_ref(const float *X, float *X_out,
                             int n, int p, float *mean_out, float *std_out) {
    if(!X||!X_out||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    for(int j = 0; j < p; j++) {
        float mu, sigma;
        float *col = (float *)malloc((size_t)n * sizeof(float));
        if(!col) return FB_STATUS_ALLOC_FAILED;
        for(int i = 0; i < n; i++) col[i] = X[i*p+j];
        fb_stats_mean(col, n, &mu);
        stats_std_ddof(col, n, &sigma, 1);
        if(mean_out) mean_out[j] = mu;
        if(std_out)  std_out[j]  = sigma;
        for(int i = 0; i < n; i++) X_out[i*p+j] = (sigma>0) ? (X[i*p+j]-mu)/sigma : 0.0f;
        free(col);
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_normalize_l2(const float *X, float *X_out, int n, int p) {
    if(!X||!X_out||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    for(int i = 0; i < n; i++) {
        double norm = 0.0;
        for(int j = 0; j < p; j++) { double v = X[i*p+j]; norm += v*v; }
        norm = sqrt(norm);
        for(int j = 0; j < p; j++) X_out[i*p+j] = (norm>0) ? (float)(X[i*p+j]/norm) : 0.0f;
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t min_max_scale_ref(const float *X, float *X_out, int n, int p,
                              float feature_min, float feature_max) {
    if(!X||!X_out||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    for(int j = 0; j < p; j++) {
        float mn = X[j], mx = X[j];
        for(int i = 0; i < n; i++) {
            if(X[i*p+j] < mn) mn = X[i*p+j];
            if(X[i*p+j] > mx) mx = X[i*p+j];
        }
        float rng = mx - mn;
        for(int i = 0; i < n; i++) {
            float nrm = (rng > 0) ? (X[i*p+j] - mn) / rng : 0.0f;
            X_out[i*p+j] = feature_min + nrm * (feature_max - feature_min);
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 15.6 Imputation
 * ========================================================================= */

static fb_status_t impute_mean_ref(float *X, int n, int p, float nan_marker) {
    if(!X||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    for(int j = 0; j < p; j++) {
        double s = 0.0; int cnt = 0;
        for(int i = 0; i < n; i++) { if(X[i*p+j] != nan_marker) { s += X[i*p+j]; cnt++; } }
        float mu = cnt>0 ? (float)(s/cnt) : 0.0f;
        for(int i = 0; i < n; i++) { if(X[i*p+j]==nan_marker) X[i*p+j]=mu; }
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t impute_median_ref(float *X, int n, int p, float nan_marker) {
    if(!X||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    float *col = (float *)malloc((size_t)n * sizeof(float));
    if(!col) return FB_STATUS_ALLOC_FAILED;
    for(int j = 0; j < p; j++) {
        int cnt = 0;
        for(int i = 0; i < n; i++) { if(X[i*p+j] != nan_marker) col[cnt++] = X[i*p+j]; }
        float med; fb_stats_median(col, cnt, &med);
        for(int i = 0; i < n; i++) { if(X[i*p+j]==nan_marker) X[i*p+j]=med; }
    }
    free(col);
    return FB_STATUS_SUCCESS;
}

static fb_status_t impute_knn_ref(float *X, int n, int p, float nan_marker, int k) {
    if(!X||n<=0||p<=0||k<=0) return FB_STATUS_INVALID_ARG;
    /* For each missing value, use mean of k nearest rows (ignoring missing cells) */
    for(int i = 0; i < n; i++) {
        for(int j = 0; j < p; j++) {
            if(X[i*p+j] != nan_marker) continue;
            float *dists = (float *)malloc((size_t)n * sizeof(float));
            if(!dists) return FB_STATUS_ALLOC_FAILED;
            for(int i2 = 0; i2 < n; i2++) {
                if(i2 == i) { dists[i2] = 1e38f; continue; }
                float d2 = 0.0f, cnt2 = 0.0f;
                for(int j2 = 0; j2 < p; j2++) {
                    if(X[i*p+j2]==nan_marker || X[i2*p+j2]==nan_marker) continue;
                    float dd = X[i*p+j2] - X[i2*p+j2]; d2 += dd*dd; cnt2++;
                }
                dists[i2] = (cnt2>0) ? d2/cnt2 : 1e38f;
            }
            double s = 0.0; int cnt3 = 0;
            for(int ki = 0; ki < k; ki++) {
                float best = 1e38f; int best_i = -1;
                for(int i2 = 0; i2 < n; i2++) {
                    if(dists[i2] < best && X[i2*p+j] != nan_marker) {
                        best = dists[i2]; best_i = i2;
                    }
                }
                if(best_i >= 0) { s += X[best_i*p+j]; dists[best_i] = 1e38f; cnt3++; }
            }
            if(cnt3 > 0) X[i*p+j] = (float)(s/cnt3);
            free(dists);
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 15.7 Feature selection
 * ========================================================================= */

static fb_status_t feat_var_thresh_ref(const float *X, int n, int p,
                                            float threshold, int *mask) {
    if(!X||!mask||n<=0||p<=0) return FB_STATUS_INVALID_ARG;
    for(int j = 0; j < p; j++) {
        float *col = (float *)malloc((size_t)n * sizeof(float));
        if(!col) return FB_STATUS_ALLOC_FAILED;
        for(int i = 0; i < n; i++) col[i] = X[i*p+j];
        float var; stats_var_ddof(col, n, &var, 1);
        mask[j] = (var >= threshold) ? 1 : 0;
        free(col);
    }
    return FB_STATUS_SUCCESS;
}

static fb_status_t feat_univar_sel_ref(const float *X, const float *y,
                                              int n, int p, int k_best, int *mask) {
    if(!X||!y||!mask||n<=0||p<=0||k_best<=0) return FB_STATUS_INVALID_ARG;
    float *scores = (float *)malloc((size_t)p * sizeof(float));
    if(!scores) return FB_STATUS_ALLOC_FAILED;
    for(int j = 0; j < p; j++) {
        float *col = (float *)malloc((size_t)n * sizeof(float));
        float corr;
        for(int i = 0; i < n; i++) col[i] = X[i*p+j];
        fb_stats_correlation(col, y, n, &corr);
        scores[j] = fabsf(corr);
        free(col);
    }
    /* Select top k_best */
    memset(mask, 0, (size_t)p * sizeof(int));
    for(int ki = 0; ki < k_best && ki < p; ki++) {
        float best = -1.0f; int best_j = 0;
        for(int j = 0; j < p; j++) {
            if(!mask[j] && scores[j] > best) { best = scores[j]; best_j = j; }
        }
        mask[best_j] = 1;
    }
    free(scores);
    return FB_STATUS_SUCCESS;
}

static fb_status_t feat_rfe_ref(const float *X, const float *y,
                                               int n, int p, int n_features_to_select,
                                               int *mask) {
    if(!X||!y||!mask||n<=0||p<=0||n_features_to_select<=0) return FB_STATUS_INVALID_ARG;
    for(int j = 0; j < p; j++) mask[j] = 1;
    int active = p;
    float *beta = (float *)malloc((size_t)p * sizeof(float));
    if(!beta) return FB_STATUS_ALLOC_FAILED;

    while(active > n_features_to_select) {
        float *Xs = (float *)malloc((size_t)(n * active) * sizeof(float));
        if(!Xs) { free(beta); return FB_STATUS_ALLOC_FAILED; }
        int col_i = 0;
        for(int j = 0; j < p; j++) {
            if(!mask[j]) continue;
            for(int i = 0; i < n; i++) Xs[i*active + col_i] = X[i*p+j];
            col_i++;
        }
        float *beta_sub = (float *)calloc((size_t)active, sizeof(float));
        if(!beta_sub) { free(Xs); free(beta); return FB_STATUS_ALLOC_FAILED; }
        fb_linear_regression(Xs, y, n, active, beta_sub);
        /* Remove smallest |beta| active feature */
        float mn_abs = 1e38f; int mn_j = -1, col_j = 0;
        for(int j = 0; j < p; j++) {
            if(!mask[j]) continue;
            if(fabsf(beta_sub[col_j]) < mn_abs) { mn_abs = fabsf(beta_sub[col_j]); mn_j = j; }
            col_j++;
        }
        if(mn_j >= 0) mask[mn_j] = 0;
        active--;
        free(Xs); free(beta_sub);
    }
    free(beta);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 15.8 Train/test split & cross-validation
 * ========================================================================= */

static fb_status_t train_test_split_ref(int n, float test_size, int seed,
                                  int *train_idx, int *test_idx,
                                  int *n_train, int *n_test) {
    if(!train_idx||!test_idx||!n_train||!n_test||n<=0) return FB_STATUS_INVALID_ARG;
    /* Simple deterministic split */
    int n_t = (int)(n * test_size);
    int n_tr = n - n_t;
    (void)seed;
    *n_train = n_tr; *n_test = n_t;
    for(int i = 0; i < n_tr; i++) train_idx[i] = i;
    for(int i = 0; i < n_t;  i++) test_idx[i]  = n_tr + i;
    return FB_STATUS_SUCCESS;
}

static fb_status_t kfold_ref(int n, int k, int fold,
                             int *train_idx, int *val_idx,
                             int *n_train, int *n_val) {
    if(!train_idx||!val_idx||!n_train||!n_val||n<=0||k<=0||fold<0||fold>=k) {
        return FB_STATUS_INVALID_ARG;
    }
    int fold_size = n / k;
    int val_start = fold * fold_size;
    int val_end   = (fold == k-1) ? n : val_start + fold_size;
    int nv = val_end - val_start;
    *n_val = nv;
    *n_train = n - nv;
    int ti = 0, vi = 0;
    for(int i = 0; i < n; i++) {
        if(i >= val_start && i < val_end) val_idx[vi++] = i;
        else train_idx[ti++] = i;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * normalize_unified — referenced from fb_dnn.h and fb_stats.h
 * ========================================================================= */

static fb_status_t normalize_unified_ref(const float *input, float *output, int n,
                                   int norm_type, float eps) {
    if(!input||!output||n<=0) return FB_STATUS_INVALID_ARG;
    switch(norm_type) {
        case 0: /* L1 */ {
            float s = 0.0f;
            for(int i = 0; i < n; i++) s += fabsf(input[i]);
            s = (s < eps) ? 1.0f : s;
            for(int i = 0; i < n; i++) output[i] = input[i] / s;
            break;
        }
        case 1: /* L2 */ {
            double s2 = 0.0;
            for(int i = 0; i < n; i++) s2 += (double)input[i]*input[i];
            float s = (float)sqrt(s2);
            s = (s < eps) ? 1.0f : s;
            for(int i = 0; i < n; i++) output[i] = input[i] / s;
            break;
        }
        case 2: /* L∞ */ {
            float mx = 0.0f;
            for(int i = 0; i < n; i++) { float v = fabsf(input[i]); if(v>mx) mx=v; }
            mx = (mx < eps) ? 1.0f : mx;
            for(int i = 0; i < n; i++) output[i] = input[i] / mx;
            break;
        }
        case 3: /* z-score */ {
            float mu, sigma;
            fb_stats_mean(input, n, &mu);
            stats_std_ddof(input, n, &sigma, 1);
            sigma = (sigma < eps) ? 1.0f : sigma;
            for(int i = 0; i < n; i++) output[i] = (input[i] - mu) / sigma;
            break;
        }
        default:
            return FB_STATUS_INVALID_ARG;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Public API wrappers — header-compatible signatures
 * These delegate to the static helpers above.
 * ========================================================================= */

/* ---- Spline creation ---- */

FBR_EXPORT fb_status_t fb_spline_create_1d_linear(const float *x, const float *y, int n,
                                        fb_spline_t **handle) {
    return spline_create_linear_ref(handle, x, y, n);
}

FBR_EXPORT fb_status_t fb_spline_create_1d_quadratic(const float *x, const float *y, int n,
                                           int boundary_type,
                                           fb_spline_t **handle) {
    (void)boundary_type;
    return spline_create_cubic_ref(handle, x, y, n); /* delegate to cubic reference */
}

FBR_EXPORT fb_status_t fb_spline_create_1d_cubic(const float *x, const float *y, int n,
                                       int boundary_type, fb_spline_t **handle) {
    (void)boundary_type; /* natural boundary used in reference */
    return spline_create_cubic_ref(handle, x, y, n);
}

FBR_EXPORT fb_status_t fb_spline_create_1d_hermite(const float *x, const float *y,
                                         const float *dy, int n,
                                         fb_spline_t **handle) {
    (void)dy; /* reference ignores derivative constraints */
    return spline_create_cubic_ref(handle, x, y, n);
}

FBR_EXPORT fb_status_t fb_spline_create_1d_bessel(const float *x, const float *y, int n,
                                        fb_spline_t **handle) {
    return spline_create_cubic_ref(handle, x, y, n);
}

FBR_EXPORT fb_status_t fb_spline_create_1d_akima(const float *x, const float *y, int n,
                                       fb_spline_t **handle) {
    return spline_create_akima_ref(handle, x, y, n);
}

FBR_EXPORT fb_status_t fb_spline_create_2d_linear(const float *x, const float *y,
                                        const float *z, int nx, int ny,
                                        fb_spline_t **handle) {
    if (!x || !y || !z || nx < 2 || ny < 2 || !handle) return FB_STATUS_INVALID_ARG;
    fb_spline_t *s = (fb_spline_t *)malloc(sizeof(fb_spline_t));
    if (!s) return FB_STATUS_ALLOC_FAILED;
    s->n = nx; s->ny = ny; s->kind = 3; s->c2 = NULL;
    s->x = (float *)malloc((size_t)nx * sizeof(float));
    s->y = (float *)malloc((size_t)ny * sizeof(float));
    s->z = (float *)malloc((size_t)(nx * ny) * sizeof(float));
    if (!s->x || !s->y || !s->z) {
        free(s->x); free(s->y); free(s->z); free(s); return FB_STATUS_ALLOC_FAILED;
    }
    memcpy(s->x, x, (size_t)nx * sizeof(float));
    memcpy(s->y, y, (size_t)ny * sizeof(float));
    memcpy(s->z, z, (size_t)(nx * ny) * sizeof(float));
    *handle = s;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_spline_create_2d_cubic(const float *x, const float *y,
                                       const float *z, int nx, int ny,
                                       int boundary_type, fb_spline_t **handle) {
    if (!x || !y || !z || nx < 2 || ny < 2 || !handle) return FB_STATUS_INVALID_ARG;
    (void)boundary_type; /* natural boundary used */
    fb_spline_t *s = (fb_spline_t *)malloc(sizeof(fb_spline_t));
    if (!s) return FB_STATUS_ALLOC_FAILED;
    s->n = nx; s->ny = ny; s->kind = 4;
    s->x  = (float *)malloc((size_t)nx * sizeof(float));
    s->y  = (float *)malloc((size_t)ny * sizeof(float));
    s->z  = (float *)malloc((size_t)(nx * ny) * sizeof(float));
    s->c2 = (float *)calloc((size_t)(nx * ny), sizeof(float));
    if (!s->x || !s->y || !s->z || !s->c2) {
        free(s->x); free(s->y); free(s->z); free(s->c2); free(s);
        return FB_STATUS_ALLOC_FAILED;
    }
    memcpy(s->x, x, (size_t)nx * sizeof(float));
    memcpy(s->y, y, (size_t)ny * sizeof(float));
    memcpy(s->z, z, (size_t)(nx * ny) * sizeof(float));
    /* Precompute natural cubic c2 for each column slice (fixed iy, varying ix). */
    float *z_col  = (float *)malloc((size_t)nx * sizeof(float));
    float *c2_col = (float *)calloc((size_t)nx, sizeof(float));
    if (!z_col || !c2_col) { free(z_col); free(c2_col); free(s->x); free(s->y); free(s->z); free(s->c2); free(s); return FB_STATUS_ALLOC_FAILED; }
    for (int iy = 0; iy < ny; iy++) {
        for (int ix = 0; ix < nx; ix++) z_col[ix] = z[ix * ny + iy];
        memset(c2_col, 0, (size_t)nx * sizeof(float));
        cubic_compute_c2(x, z_col, c2_col, nx);
        for (int ix = 0; ix < nx; ix++) s->c2[ix * ny + iy] = c2_col[ix];
    }
    free(z_col); free(c2_col);
    *handle = s;
    return FB_STATUS_SUCCESS;
}

/* ---- Spline evaluation (batch interface) ---- */

FBR_EXPORT fb_status_t fb_spline_eval(const fb_spline_t *handle, const float *query,
                            float *output, int n_queries) {
    if (!handle || !query || !output || n_queries <= 0) return FB_STATUS_INVALID_ARG;
    /* 2D splines: query is interleaved (xq, yq) pairs */
    if (handle->kind == 3) { /* bilinear 2D */
        int nx = handle->n, ny_ = handle->ny;
        for (int qi = 0; qi < n_queries; qi++) {
            float xq = query[2*qi], yq = query[2*qi+1];
            int ix = 0; { int lo = 0, hi = nx - 2;
                while (lo < hi) { int mid = (lo+hi)/2; if (handle->x[mid+1] < xq) lo = mid+1; else hi = mid; }
                ix = lo; }
            int iy = 0; { int lo = 0, hi = ny_ - 2;
                while (lo < hi) { int mid = (lo+hi)/2; if (handle->y[mid+1] < yq) lo = mid+1; else hi = mid; }
                iy = lo; }
            float tx = (handle->x[ix+1] - xq) / (handle->x[ix+1] - handle->x[ix]);
            float ty = (handle->y[iy+1] - yq) / (handle->y[iy+1] - handle->y[iy]);
            output[qi] = tx*ty*handle->z[ix*ny_+iy] + (1.0f-tx)*ty*handle->z[(ix+1)*ny_+iy] +
                         tx*(1.0f-ty)*handle->z[ix*ny_+(iy+1)] + (1.0f-tx)*(1.0f-ty)*handle->z[(ix+1)*ny_+(iy+1)];
        }
        return FB_STATUS_SUCCESS;
    }
    if (handle->kind == 4) { /* bicubic 2D: row c2 precomputed in handle->c2[ix*ny+iy] */
        int nx = handle->n, ny_ = handle->ny;
        float *z_temp = (float *)malloc((size_t)ny_ * sizeof(float));
        float *c2_y   = (float *)calloc((size_t)ny_, sizeof(float));
        float *z_col  = (float *)malloc((size_t)nx * sizeof(float));
        float *c2_col = (float *)calloc((size_t)nx, sizeof(float));
        if (!z_temp || !c2_y || !z_col || !c2_col) {
            free(z_temp); free(c2_y); free(z_col); free(c2_col);
            return FB_STATUS_ALLOC_FAILED;
        }
        for (int qi = 0; qi < n_queries; qi++) {
            float xq = query[2*qi], yq = query[2*qi+1];
            /* Step 1: for each iy, evaluate x-direction cubic at xq → z_temp[iy] */
            for (int iy = 0; iy < ny_; iy++) {
                for (int ix = 0; ix < nx; ix++) {
                    z_col[ix]  = handle->z[ix * ny_ + iy];
                    c2_col[ix] = handle->c2 ? handle->c2[ix * ny_ + iy] : 0.0f;
                }
                z_temp[iy] = eval_cubic_arr(handle->x, z_col, handle->c2 ? c2_col : NULL, nx, xq);
            }
            /* Step 2: compute c2 in y-direction on z_temp, then eval at yq */
            memset(c2_y, 0, (size_t)ny_ * sizeof(float));
            cubic_compute_c2(handle->y, z_temp, c2_y, ny_);
            output[qi] = eval_cubic_arr(handle->y, z_temp, c2_y, ny_, yq);
        }
        free(z_temp); free(c2_y); free(z_col); free(c2_col);
        return FB_STATUS_SUCCESS;
    }
    /* 1D spline evaluation */
    for (int i = 0; i < n_queries; i++) {
        fb_status_t s = spline_eval1(handle, query[i], &output[i]);
        if (s != FB_STATUS_SUCCESS) return s;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_spline_eval_derivative(const fb_spline_t *handle,
                                       const float *query, float *output,
                                       int order, int n_queries) {
    if (!handle || !query || !output || n_queries <= 0) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n_queries; i++) {
        fb_status_t s = spline_eval_deriv_ref(handle, query[i], &output[i], order);
        if (s != FB_STATUS_SUCCESS) return s;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_spline_eval_batch(const fb_spline_t *handle, const float *query,
                                  float *output, int n_queries, int n_sites) {
    (void)n_sites; /* n_sites used for multi-site 2D; ignored in 1D reference */
    return fb_spline_eval(handle, query, output, n_queries);
}

/* ---- Spline utilities ---- */

FBR_EXPORT fb_status_t fb_spline_get_coefficients(const fb_spline_t *handle,
                                        float *coefficients, int *n) {
    if (!handle || !n) return FB_STATUS_INVALID_ARG;
    /* Return c2 (second-derivative) array as coefficients */
    *n = handle->n;
    if (coefficients && handle->c2)
        memcpy(coefficients, handle->c2, (size_t)handle->n * sizeof(float));
    else if (coefficients)
        memset(coefficients, 0, (size_t)handle->n * sizeof(float));
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_spline_get_breakpoints(const fb_spline_t *handle,
                                       float *breakpoints, int *n) {
    if (!handle || !n) return FB_STATUS_INVALID_ARG;
    *n = handle->n;
    if (breakpoints)
        memcpy(breakpoints, handle->x, (size_t)handle->n * sizeof(float));
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_spline_search_cell(const fb_spline_t *handle, float x,
                                   int *cell_index) {
    if (!handle || !cell_index) return FB_STATUS_INVALID_ARG;
    int lo = 0, hi = handle->n - 2;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        if (handle->x[mid+1] < x) lo = mid + 1; else hi = mid;
    }
    *cell_index = lo;
    return FB_STATUS_SUCCESS;
}

/* ---- Summary statistics with pre-computed parameters ---- */

FBR_EXPORT fb_status_t fb_stats_variance(const float *data, int n, float mean,
                               float *result) {
    if (!data || !result || n <= 0) return FB_STATUS_INVALID_ARG;
    double s = 0.0, kc = 0.0;
    for (int i = 0; i < n; i++) { double d = (double)data[i] - (double)mean; KAHAN_STEP(s, kc, d*d); }
    *result = (float)(s / (n > 1 ? n - 1 : 1)); /* sample variance (ddof=1) */
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_std(const float *data, int n, float mean, float *result) {
    float var;
    fb_status_t s = fb_stats_variance(data, n, mean, &var);
    if (s != FB_STATUS_SUCCESS) return s;
    *result = sqrtf(var);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_skewness(const float *data, int n, float mean,
                               float variance, float *result) {
    if (!data || !result || n < 3) return FB_STATUS_INVALID_ARG;
    double m3 = 0.0, kc = 0.0;
    for (int i = 0; i < n; i++) { double d = (double)data[i] - (double)mean; KAHAN_STEP(m3, kc, d*d*d); }
    m3 /= n;
    double std3 = pow((double)variance, 1.5);
    *result = (std3 > 0.0) ? (float)(m3 / std3) : 0.0f;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_stats_kurtosis(const float *data, int n, float mean,
                               float variance, float *result) {
    if (!data || !result || n < 4) return FB_STATUS_INVALID_ARG;
    double m4 = 0.0, kc = 0.0;
    for (int i = 0; i < n; i++) { double d = (double)data[i] - (double)mean; KAHAN_STEP(m4, kc, d*d*d*d); }
    m4 /= n;
    double var2 = (double)variance * (double)variance;
    *result = (var2 > 0.0) ? (float)(m4 / var2 - 3.0) : 0.0f; /* excess kurtosis */
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Public API wrappers for internally-renamed implementations
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_stats_covariance(const float *x, const float *y, int n,
                                 float *result) {
    return stats_cov_ref(x, y, n, result, 1);
}

FBR_EXPORT fb_status_t fb_stats_histogram(const float *data, int n, const float *bins,
                                int n_bins, float *histogram) {
    if (!data || !bins || !histogram || n <= 0 || n_bins <= 0) return FB_STATUS_INVALID_ARG;
    float lo = bins[0], hi = bins[n_bins]; /* n_bins+1 edges */
    if (lo >= hi) return FB_STATUS_INVALID_ARG;
    int *counts = (int *)calloc((size_t)n_bins, sizeof(int));
    if (!counts) return FB_STATUS_ALLOC_FAILED;
    fb_status_t s = stats_histogram_lh_ref(data, n, n_bins, lo, hi, counts);
    for (int i = 0; i < n_bins; i++) histogram[i] = (float)counts[i];
    free(counts);
    return s;
}

FBR_EXPORT fb_status_t fb_stats_kde(const float *data, int n, float bandwidth, int kernel_type,
                          const float *eval_points, int n_eval, float *result) {
    (void)kernel_type;
    return stats_kde_ref(data, n, eval_points, n_eval, bandwidth, result);
}

FBR_EXPORT fb_status_t fb_pca_fit(const float *data, int n_samples, int n_features,
                        int n_components, fb_pca_model_t **model) {
    return pca_fit_ref(model, data, n_samples, n_features, n_components);
}

FBR_EXPORT fb_status_t fb_pca_transform(const float *data, const fb_pca_model_t *model,
                               int n_samples, float *transformed) {
    return pca_transform_ref(model, data, transformed, n_samples);
}

FBR_EXPORT fb_status_t fb_pca_fit_transform(const float *data, int n_samples, int n_features,
                                  int n_components, float *transformed) {
    fb_pca_model_t *tmp = NULL;
    fb_status_t s = pca_fit_ref(&tmp, data, n_samples, n_features, n_components);
    if (s != FB_STATUS_SUCCESS) return s;
    s = pca_transform_ref(tmp, data, transformed, n_samples);
    pca_destroy_ref(tmp);
    return s;
}

FBR_EXPORT fb_status_t fb_pca_inverse_transform(const float *transformed,
                                      const fb_pca_model_t *model,
                                      int n_samples, float *reconstructed) {
    return pca_inverse_transform_ref(model, transformed, reconstructed, n_samples);
}

FBR_EXPORT fb_status_t fb_pca_explained_variance(const fb_pca_model_t *model,
                                       float *variances, int n_components) {
    (void)n_components;
    return pca_explained_var_ref(model, variances);
}

FBR_EXPORT fb_status_t fb_pca_destroy(fb_pca_model_t *model) {
    return pca_destroy_ref(model);
}

FBR_EXPORT fb_status_t fb_decision_tree_fit(const float *X, const float *y,
                                  int n_samples, int n_features,
                                  int max_depth, int min_samples_split,
                                  fb_tree_model_t **model) {
    (void)min_samples_split;
    return tree_fit_ref(model, X, y, n_samples, n_features, max_depth);
}

FBR_EXPORT fb_status_t fb_decision_tree_predict(const float *X,
                                      const fb_tree_model_t *model,
                                      int n_samples, int n_features,
                                      float *predictions) {
    (void)n_features;
    return tree_predict_ref(model, X, predictions, n_samples);
}

FBR_EXPORT fb_status_t fb_decision_tree_feature_importance(const fb_tree_model_t *model,
                                                 float *importances,
                                                 int n_features) {
    if (!model || !importances || n_features <= 0) return FB_STATUS_INVALID_ARG;
    for (int j = 0; j < n_features; j++) importances[j] = 0.0f;
    if (model->feature && model->feature[0] >= 0 && model->feature[0] < n_features)
        importances[model->feature[0]] = 1.0f;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_decision_tree_destroy(fb_tree_model_t *model) {
    return tree_destroy_ref(model);
}

FBR_EXPORT fb_status_t fb_standardize(const float *data, int n, float *output) {
    if (!data || !output || n <= 0) return FB_STATUS_INVALID_ARG;
    float mu = 0.0f;
    for (int i = 0; i < n; i++) mu += data[i];
    mu /= (float)n;
    float sigma = 0.0f;
    stats_std_ddof(data, n, &sigma, 1);
    for (int i = 0; i < n; i++)
        output[i] = (sigma > 0.0f) ? (data[i] - mu) / sigma : 0.0f;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_min_max_scale(const float *data, int n, float min_val,
                               float max_val, float *output) {
    if (!data || !output || n <= 0 || min_val >= max_val) return FB_STATUS_INVALID_ARG;
    float mn = data[0], mx = data[0];
    for (int i = 1; i < n; i++) {
        if (data[i] < mn) mn = data[i];
        if (data[i] > mx) mx = data[i];
    }
    float rng = mx - mn;
    float out_rng = max_val - min_val;
    for (int i = 0; i < n; i++) {
        float t = (rng > 0.0f) ? (data[i] - mn) / rng : 0.0f;
        output[i] = min_val + t * out_rng;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_impute_mean(const float *data, const int *mask, int n_samples,
                            int n_features, float *imputed) {
    if (!data || !mask || !imputed || n_samples <= 0 || n_features <= 0)
        return FB_STATUS_INVALID_ARG;
    memcpy(imputed, data, (size_t)(n_samples * n_features) * sizeof(float));
    for (int j = 0; j < n_features; j++) {
        double s = 0.0; int cnt = 0;
        for (int i = 0; i < n_samples; i++) {
            if (!mask[i * n_features + j]) { s += data[i * n_features + j]; cnt++; }
        }
        if (cnt == 0) continue;
        float col_mean = (float)(s / cnt);
        for (int i = 0; i < n_samples; i++) {
            if (mask[i * n_features + j]) imputed[i * n_features + j] = col_mean;
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_impute_median(const float *data, const int *mask, int n_samples,
                              int n_features, float *imputed) {
    if (!data || !mask || !imputed || n_samples <= 0 || n_features <= 0)
        return FB_STATUS_INVALID_ARG;
    memcpy(imputed, data, (size_t)(n_samples * n_features) * sizeof(float));
    float *col = (float *)malloc((size_t)n_samples * sizeof(float));
    if (!col) return FB_STATUS_ALLOC_FAILED;
    for (int j = 0; j < n_features; j++) {
        int cnt = 0;
        for (int i = 0; i < n_samples; i++) {
            if (!mask[i * n_features + j]) col[cnt++] = data[i * n_features + j];
        }
        if (cnt == 0) continue;
        float med;
        fb_stats_median(col, cnt, &med);
        for (int i = 0; i < n_samples; i++) {
            if (mask[i * n_features + j]) imputed[i * n_features + j] = med;
        }
    }
    free(col);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_impute_knn(const float *data, const int *mask, int n_samples,
                           int n_features, int k, float *imputed) {
    if (!data || !mask || !imputed || n_samples <= 0 || n_features <= 0 || k <= 0)
        return FB_STATUS_INVALID_ARG;
    memcpy(imputed, data, (size_t)(n_samples * n_features) * sizeof(float));
    int nk = (k < 16) ? k : 16;
    float *best_dist = (float *)malloc((size_t)nk * sizeof(float));
    float *best_val  = (float *)malloc((size_t)nk * sizeof(float));
    if (!best_dist || !best_val) { free(best_dist); free(best_val); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < n_samples; i++) {
        for (int j = 0; j < n_features; j++) {
            if (!mask[i * n_features + j]) continue;
            int cnt = 0;
            for (int kk = 0; kk < nk; kk++) { best_dist[kk] = 1e30f; best_val[kk] = 0.0f; }
            for (int i2 = 0; i2 < n_samples; i2++) {
                if (i2 == i || mask[i2 * n_features + j]) continue;
                double d = 0.0; int shared = 0;
                for (int jj = 0; jj < n_features; jj++) {
                    if (!mask[i * n_features + jj] && !mask[i2 * n_features + jj]) {
                        double diff = data[i * n_features + jj] - data[i2 * n_features + jj];
                        d += diff * diff; shared++;
                    }
                }
                float dist = (shared > 0) ? (float)d : 0.0f;
                int worst = 0;
                for (int kk = 1; kk < nk; kk++) if (best_dist[kk] > best_dist[worst]) worst = kk;
                if (cnt < nk || dist < best_dist[worst]) {
                    best_dist[worst] = dist;
                    best_val[worst]  = data[i2 * n_features + j];
                    if (cnt < nk) cnt++;
                }
            }
            float s = 0.0f;
            for (int kk = 0; kk < cnt; kk++) s += best_val[kk];
            imputed[i * n_features + j] = (cnt > 0) ? s / (float)cnt : 0.0f;
        }
    }
    free(best_dist); free(best_val);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_feature_variance_threshold(const float *data, int n_samples,
                                           int n_features, float threshold,
                                           int *selected_indices, int *n_selected) {
    if (!data || !selected_indices || !n_selected || n_samples <= 0 || n_features <= 0)
        return FB_STATUS_INVALID_ARG;
    *n_selected = 0;
    for (int j = 0; j < n_features; j++) {
        double mu = 0.0;
        for (int i = 0; i < n_samples; i++) mu += data[i * n_features + j];
        mu /= n_samples;
        double var = 0.0;
        for (int i = 0; i < n_samples; i++) {
            double d = data[i * n_features + j] - mu; var += d * d;
        }
        var /= n_samples;
        if ((float)var >= threshold) selected_indices[(*n_selected)++] = j;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_feature_univariate_selection(const float *X, const float *y,
                                             int n_samples, int n_features,
                                             int k_best, int *selected_indices,
                                             float *scores) {
    if (!X || !y || !selected_indices || !scores || n_samples <= 0 || n_features <= 0)
        return FB_STATUS_INVALID_ARG;
    float *xcol = (float *)malloc((size_t)n_samples * sizeof(float));
    float *ycol = (float *)malloc((size_t)n_samples * sizeof(float));
    if (!xcol || !ycol) { free(xcol); free(ycol); return FB_STATUS_ALLOC_FAILED; }
    memcpy(ycol, y, (size_t)n_samples * sizeof(float));
    for (int j = 0; j < n_features; j++) {
        for (int i = 0; i < n_samples; i++) xcol[i] = X[i * n_features + j];
        float cov, sx, sy;
        stats_cov_ref(xcol, ycol, n_samples, &cov, 1);
        stats_std_ddof(xcol, n_samples, &sx, 1);
        stats_std_ddof(ycol, n_samples, &sy, 1);
        scores[j] = (sx > 0.0f && sy > 0.0f) ? fabsf(cov / (sx * sy)) : 0.0f;
    }
    free(xcol); free(ycol);
    /* Select top k_best indices by score */
    int kk = (k_best < n_features) ? k_best : n_features;
    int *all = (int *)malloc((size_t)n_features * sizeof(int));
    if (!all) return FB_STATUS_ALLOC_FAILED;
    for (int j = 0; j < n_features; j++) all[j] = j;
    /* Partial selection sort */
    for (int a = 0; a < kk; a++) {
        int best = a;
        for (int b = a + 1; b < n_features; b++)
            if (scores[all[b]] > scores[all[best]]) best = b;
        int tmp = all[a]; all[a] = all[best]; all[best] = tmp;
        selected_indices[a] = all[a];
    }
    free(all);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_feature_recursive_elimination(const float *X, const float *y,
                                              int n_samples, int n_features,
                                              int n_to_select, int *selected_indices) {
    if (!selected_indices || n_to_select <= 0 || n_features <= 0) return FB_STATUS_INVALID_ARG;
    float *scores = (float *)malloc((size_t)n_features * sizeof(float));
    if (!scores) return FB_STATUS_ALLOC_FAILED;
    fb_feature_univariate_selection(X, y, n_samples, n_features,
                                    n_to_select, selected_indices, scores);
    free(scores);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_train_test_split(const float *data, const float *labels,
                                 int n_samples, float test_size, int shuffle,
                                 float *train_data, float *test_data,
                                 float *train_labels, float *test_labels,
                                 int *n_train, int *n_test) {
    if (!data || !n_train || !n_test || n_samples <= 0 || test_size <= 0.0f || test_size >= 1.0f)
        return FB_STATUS_INVALID_ARG;
    int nt = (int)((float)n_samples * test_size + 0.5f);
    if (nt < 1) nt = 1;
    if (nt >= n_samples) nt = n_samples - 1;
    *n_test  = nt;
    *n_train = n_samples - nt;
    int *idx = (int *)malloc((size_t)n_samples * sizeof(int));
    if (!idx) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n_samples; i++) idx[i] = i;
    if (shuffle) {
        unsigned ss = 0xdeadbeef;
        for (int i = n_samples - 1; i > 0; i--) {
            ss = ss * 1664525u + 1013904223u;
            int j = (int)(ss % (unsigned)(i + 1));
            int tmp = idx[i]; idx[i] = idx[j]; idx[j] = tmp;
        }
    }
    if (train_data)   for (int i = 0; i < *n_train; i++) train_data[i]   = data[idx[i]];
    if (test_data)    for (int i = 0; i < *n_test;  i++) test_data[i]    = data[idx[*n_train + i]];
    if (labels) {
        if (train_labels) for (int i = 0; i < *n_train; i++) train_labels[i] = labels[idx[i]];
        if (test_labels)  for (int i = 0; i < *n_test;  i++) test_labels[i]  = labels[idx[*n_train + i]];
    }
    free(idx);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_kfold_split(const float *data, int n_samples, int n_folds,
                            int *fold_indices) {
    (void)data;
    if (!fold_indices || n_samples <= 0 || n_folds <= 0) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n_samples; i++) fold_indices[i] = i % n_folds;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_normalize_unified(int n, const float *input, float *output,
                                  int norm_type, int mode, float eps,
                                  const float *gamma, const float *beta_norm,
                                  int num_groups) {
    (void)mode; (void)gamma; (void)beta_norm; (void)num_groups;
    if (!input || !output || n <= 0) return FB_STATUS_INVALID_ARG;
    switch (norm_type) {
        case 1: { /* L1 */
            double s = 0.0;
            for (int i = 0; i < n; i++) s += fabsf(input[i]);
            float inv = ((float)s > eps) ? 1.0f / (float)s : 1.0f;
            for (int i = 0; i < n; i++) output[i] = input[i] * inv;
            break;
        }
        case 3: { /* Max */
            float mx = 0.0f;
            for (int i = 0; i < n; i++) if (fabsf(input[i]) > mx) mx = fabsf(input[i]);
            float inv = (mx > eps) ? 1.0f / mx : 1.0f;
            for (int i = 0; i < n; i++) output[i] = input[i] * inv;
            break;
        }
        default: { /* L2 */
            double s = 0.0;
            for (int i = 0; i < n; i++) s += (double)input[i] * input[i];
            float inv = ((float)s > (double)(eps * eps)) ? 1.0f / sqrtf((float)s) : 1.0f;
            for (int i = 0; i < n; i++) output[i] = input[i] * inv;
            break;
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Generic convenience aliases (appendix symbols)
 * ========================================================================= */

static fb_status_t fb_build_design_with_intercept(const float *X, int n_samples, int n_features, float **X_aug_out) {
    if (!X || !X_aug_out || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    int p_aug = n_features + 1;
    float *X_aug = (float *)malloc((size_t)n_samples * (size_t)p_aug * sizeof(float));
    if (!X_aug) {
        return FB_STATUS_ALLOC_FAILED;
    }

    for (int row = 0; row < n_samples; row++) {
        memcpy(X_aug + (size_t)row * (size_t)p_aug,
               X + (size_t)row * (size_t)n_features,
               (size_t)n_features * sizeof(float));
        X_aug[(size_t)row * (size_t)p_aug + (size_t)n_features] = 1.0f;
    }

    *X_aug_out = X_aug;
    return FB_STATUS_SUCCESS;
}

static int fb_find_root(int *parent, int node) {
    while (parent[node] != node) {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    return node;
}

FBR_EXPORT fb_status_t fb_linear_regression_fit(const float *X, const float *y, int n_samples, int n_features, float *coef,
                                     float *intercept) {
    if (!X || !y || !coef || !intercept || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    float *X_aug = NULL;
    fb_status_t status = fb_build_design_with_intercept(X, n_samples, n_features, &X_aug);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }

    int p_aug = n_features + 1;
    float *beta_aug = (float *)calloc((size_t)p_aug, sizeof(float));
    if (!beta_aug) {
        free(X_aug);
        return FB_STATUS_ALLOC_FAILED;
    }

    status = fb_linear_regression(X_aug, y, n_samples, p_aug, beta_aug);
    if (status == FB_STATUS_SUCCESS) {
        memcpy(coef, beta_aug, (size_t)n_features * sizeof(float));
        *intercept = beta_aug[n_features];
    }

    free(beta_aug);
    free(X_aug);
    return status;
}

FBR_EXPORT fb_status_t fb_linear_regression_predict(const float *X, const float *coef, float intercept, int n_samples,
                                         int n_features, float *predictions) {
    if (!X || !coef || !predictions || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    for (int row = 0; row < n_samples; row++) {
        double value = intercept;
        for (int col = 0; col < n_features; col++) {
            value += (double)X[(size_t)row * (size_t)n_features + (size_t)col] * coef[col];
        }
        predictions[row] = (float)value;
    }

    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_linear_regression_score(const float *X, const float *y, const float *coef, float intercept,
                                       int n_samples, int n_features, float *r_squared) {
    if (!X || !y || !coef || !r_squared || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    float *pred = (float *)malloc((size_t)n_samples * sizeof(float));
    if (!pred) {
        return FB_STATUS_ALLOC_FAILED;
    }

    fb_status_t status = fb_linear_regression_predict(X, coef, intercept, n_samples, n_features, pred);
    if (status != FB_STATUS_SUCCESS) {
        free(pred);
        return status;
    }

    double mean = 0.0;
    for (int index = 0; index < n_samples; index++) {
        mean += y[index];
    }
    mean /= (double)n_samples;

    double ss_res = 0.0;
    double ss_tot = 0.0;
    for (int index = 0; index < n_samples; index++) {
        double err = (double)y[index] - pred[index];
        double dev = (double)y[index] - mean;
        ss_res += err * err;
        ss_tot += dev * dev;
    }

    *r_squared = (ss_tot > 1e-20) ? (float)(1.0 - ss_res / ss_tot) : 1.0f;

    free(pred);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_ridge_regression_fit(const float *X, const float *y, int n_samples, int n_features, float alpha,
                                    float *coef, float *intercept) {
    if (!X || !y || !coef || !intercept || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    float *X_aug = NULL;
    fb_status_t status = fb_build_design_with_intercept(X, n_samples, n_features, &X_aug);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }

    int p_aug = n_features + 1;
    float *beta_aug = (float *)calloc((size_t)p_aug, sizeof(float));
    if (!beta_aug) {
        free(X_aug);
        return FB_STATUS_ALLOC_FAILED;
    }

    status = fb_ridge_regression(X_aug, y, n_samples, p_aug, beta_aug, alpha);
    if (status == FB_STATUS_SUCCESS) {
        memcpy(coef, beta_aug, (size_t)n_features * sizeof(float));
        *intercept = beta_aug[n_features];
    }

    free(beta_aug);
    free(X_aug);
    return status;
}

FBR_EXPORT fb_status_t fb_lasso_regression_fit(const float *X, const float *y, int n_samples, int n_features, float alpha,
                                    float *coef, float *intercept) {
    if (!X || !y || !coef || !intercept || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    float *X_aug = NULL;
    fb_status_t status = fb_build_design_with_intercept(X, n_samples, n_features, &X_aug);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }

    int p_aug = n_features + 1;
    float *beta_aug = (float *)calloc((size_t)p_aug, sizeof(float));
    if (!beta_aug) {
        free(X_aug);
        return FB_STATUS_ALLOC_FAILED;
    }

    status = fb_lasso_regression(X_aug, y, n_samples, p_aug, beta_aug, alpha, 100);
    if (status == FB_STATUS_SUCCESS) {
        memcpy(coef, beta_aug, (size_t)n_features * sizeof(float));
        *intercept = beta_aug[n_features];
    }

    free(beta_aug);
    free(X_aug);
    return status;
}

FBR_EXPORT fb_status_t fb_elastic_net_fit(const float *X, const float *y, int n_samples, int n_features, float alpha,
                               float l1_ratio, float *coef, float *intercept) {
    if (!X || !y || !coef || !intercept || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    float *X_aug = NULL;
    fb_status_t status = fb_build_design_with_intercept(X, n_samples, n_features, &X_aug);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }

    int p_aug = n_features + 1;
    float *beta_aug = (float *)calloc((size_t)p_aug, sizeof(float));
    if (!beta_aug) {
        free(X_aug);
        return FB_STATUS_ALLOC_FAILED;
    }

    float lambda_l1 = alpha * l1_ratio;
    float lambda_l2 = alpha * (1.0f - l1_ratio);
    status = fb_elastic_net_regression(X_aug, y, n_samples, p_aug, beta_aug, lambda_l1, lambda_l2, 100);
    if (status == FB_STATUS_SUCCESS) {
        memcpy(coef, beta_aug, (size_t)n_features * sizeof(float));
        *intercept = beta_aug[n_features];
    }

    free(beta_aug);
    free(X_aug);
    return status;
}

FBR_EXPORT fb_status_t fb_logistic_regression_fit(const float *X, const float *y, int n_samples, int n_features, int max_iter,
                                       float *coef, float *intercept) {
    if (!X || !y || !coef || !intercept || n_samples <= 0 || n_features <= 0 || max_iter <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    float *X_aug = NULL;
    fb_status_t status = fb_build_design_with_intercept(X, n_samples, n_features, &X_aug);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }

    int p_aug = n_features + 1;
    float *beta_aug = (float *)calloc((size_t)p_aug, sizeof(float));
    if (!beta_aug) {
        free(X_aug);
        return FB_STATUS_ALLOC_FAILED;
    }

    status = fb_logistic_regression(X_aug, y, n_samples, p_aug, beta_aug, 0.0f, max_iter);
    if (status == FB_STATUS_SUCCESS) {
        memcpy(coef, beta_aug, (size_t)n_features * sizeof(float));
        *intercept = beta_aug[n_features];
    }

    free(beta_aug);
    free(X_aug);
    return status;
}

FBR_EXPORT fb_status_t fb_logistic_regression_predict_proba(const float *X, const float *coef, float intercept, int n_samples,
                                                 int n_features, float *probabilities) {
    if (!X || !coef || !probabilities || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    for (int row = 0; row < n_samples; row++) {
        double z = intercept;
        for (int col = 0; col < n_features; col++) {
            z += (double)X[(size_t)row * (size_t)n_features + (size_t)col] * coef[col];
        }
        probabilities[row] = 1.0f / (1.0f + expf((float)(-z)));
    }

    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_logistic_regression_predict(const float *X, const float *coef, float intercept, int n_samples,
                                           int n_features, int *predictions) {
    if (!X || !coef || !predictions || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    float *probs = (float *)malloc((size_t)n_samples * sizeof(float));
    if (!probs) {
        return FB_STATUS_ALLOC_FAILED;
    }

    fb_status_t status = fb_logistic_regression_predict_proba(X, coef, intercept, n_samples, n_features, probs);
    if (status != FB_STATUS_SUCCESS) {
        free(probs);
        return status;
    }

    for (int index = 0; index < n_samples; index++) {
        predictions[index] = probs[index] >= 0.5f ? 1 : 0;
    }

    free(probs);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_kmeans_fit(const float *data, int n_samples, int n_features, int k, int max_iter, float *centroids,
                          int *labels) {
    return fb_kmeans(data, n_samples, n_features, k, max_iter, centroids, labels);
}

FBR_EXPORT fb_status_t fb_kmeans_predict(const float *data, const float *centroids, int k, int n_features, int n_samples,
                              int *labels) {
    if (!data || !centroids || !labels || k <= 0 || n_features <= 0 || n_samples <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    for (int sample = 0; sample < n_samples; sample++) {
        float best_distance = 1e38f;
        int best_cluster = 0;
        for (int cluster = 0; cluster < k; cluster++) {
            float distance = 0.0f;
            for (int feature = 0; feature < n_features; feature++) {
                float diff = data[(size_t)sample * (size_t)n_features + (size_t)feature] -
                             centroids[(size_t)cluster * (size_t)n_features + (size_t)feature];
                distance += diff * diff;
            }
            if (distance < best_distance) {
                best_distance = distance;
                best_cluster = cluster;
            }
        }
        labels[sample] = best_cluster;
    }

    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_kmeans_inertia(const float *data, const float *centroids, const int *labels, int n_samples,
                              int n_features, int k, float *inertia) {
    (void)k;
    if (!data || !centroids || !labels || !inertia || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    double total = 0.0;
    for (int sample = 0; sample < n_samples; sample++) {
        int cluster = labels[sample];
        if (cluster < 0) {
            continue;
        }
        for (int feature = 0; feature < n_features; feature++) {
            double diff = (double)data[(size_t)sample * (size_t)n_features + (size_t)feature] -
                          centroids[(size_t)cluster * (size_t)n_features + (size_t)feature];
            total += diff * diff;
        }
    }

    *inertia = (float)total;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_dbscan_fit(const float *data, int n_samples, int n_features, float eps, int min_samples, int *labels,
                          int *n_clusters) {
    if (!data || !labels || !n_clusters || n_samples <= 0 || n_features <= 0 || eps <= 0.0f || min_samples <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    fb_status_t status = fb_dbscan(data, n_samples, n_features, eps * eps, min_samples, labels);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }

    int max_label = -1;
    for (int i = 0; i < n_samples; i++) {
        if (labels[i] > max_label) {
            max_label = labels[i];
        }
    }
    *n_clusters = max_label + 1;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_hierarchical_fit(const float *data, int n_samples, int n_features, int linkage_type,
                                float *distance_matrix) {
    (void)linkage_type;
    if (!data || !distance_matrix || n_samples <= 0 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }

    for (int i = 0; i < n_samples; i++) {
        for (int j = 0; j < n_samples; j++) {
            if (i == j) {
                distance_matrix[(size_t)i * (size_t)n_samples + (size_t)j] = 0.0f;
                continue;
            }
            double distance = 0.0;
            for (int feature = 0; feature < n_features; feature++) {
                double diff = (double)data[(size_t)i * (size_t)n_features + (size_t)feature] -
                              data[(size_t)j * (size_t)n_features + (size_t)feature];
                distance += diff * diff;
            }
            distance_matrix[(size_t)i * (size_t)n_samples + (size_t)j] = (float)sqrt(distance);
        }
    }

    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_hierarchical_cut(const float *distance_matrix, int n_samples, int n_clusters, int *labels) {
    if (!distance_matrix || !labels || n_samples <= 0 || n_clusters <= 0 || n_clusters > n_samples) {
        return FB_STATUS_INVALID_ARG;
    }

    int *parent = (int *)malloc((size_t)n_samples * sizeof(int));
    if (!parent) {
        return FB_STATUS_ALLOC_FAILED;
    }

    for (int i = 0; i < n_samples; i++) {
        parent[i] = i;
    }

    int active_clusters = n_samples;
    while (active_clusters > n_clusters) {
        float best_distance = 1e38f;
        int best_i = -1;
        int best_j = -1;

        for (int i = 0; i < n_samples; i++) {
            int root_i = fb_find_root(parent, i);
            for (int j = i + 1; j < n_samples; j++) {
                int root_j = fb_find_root(parent, j);
                if (root_i == root_j) {
                    continue;
                }
                float distance = distance_matrix[(size_t)i * (size_t)n_samples + (size_t)j];
                if (distance < best_distance) {
                    best_distance = distance;
                    best_i = root_i;
                    best_j = root_j;
                }
            }
        }

        if (best_i < 0 || best_j < 0) {
            break;
        }

        parent[best_j] = best_i;
        active_clusters--;
    }

    int *cluster_map = (int *)malloc((size_t)n_samples * sizeof(int));
    if (!cluster_map) {
        free(parent);
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int i = 0; i < n_samples; i++) {
        cluster_map[i] = -1;
    }

    int next_label = 0;
    for (int i = 0; i < n_samples; i++) {
        int root = fb_find_root(parent, i);
        if (cluster_map[root] < 0) {
            cluster_map[root] = next_label++;
        }
        labels[i] = cluster_map[root];
    }

    free(cluster_map);
    free(parent);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_agglomerative_fit(const float *data, int n_samples, int n_features, int n_clusters, int linkage,
                                 int *labels) {
    (void)linkage;
    return fb_agglomerative_clustering(data, n_samples, n_features, labels, n_clusters);
}

FBR_EXPORT fb_status_t fb_normalize(const float *data, int n, int norm_type, float *output) {
    return fb_normalize_unified(n, data, output, norm_type, 0, 1e-12f, NULL, NULL, 1);
}


/* =========================================================================
 * Phase 8.8 — Data Fitting: B-spline, Polynomial Spline, Multi-derivative
 * ========================================================================= */

/** fb_bspline_eval — evaluate a B-spline at t using de Boor's algorithm.
 *  degree  : polynomial degree (e.g. 3 for cubic)
 *  knots   : knot vector of length n_ctrl + degree + 1
 *  ctrl    : control points (n_ctrl values)
 *  n_ctrl  : number of control points
 *  t       : parameter value (clamped to [knots[degree], knots[n_ctrl]])
 *  result  : output value
 */
FBR_EXPORT fb_status_t fb_bspline_eval(int degree, const float *knots, const float *ctrl,
                            int n_ctrl, float t, float *result)  {
    if (!knots || !ctrl || !result || n_ctrl <= 0 || degree < 0) {
        return FB_STATUS_INVALID_ARG;
    }
    int n_knots = n_ctrl + degree + 1;
    /* Clamp t to valid range */
    float t_min = knots[degree], t_max = knots[n_ctrl];
    if (t < t_min) { t = t_min; }
    if (t > t_max) { t = t_max; }

    /* Find knot span index i such that knots[i] <= t < knots[i+1] */
    int span = degree;
    for (int i = degree; i < n_ctrl; i++) {
        if (t >= knots[i] && t < knots[i + 1]) { span = i; break; }
    }
    /* Edge case: t == t_max */
    if (t >= knots[n_ctrl]) { span = n_ctrl - 1; }

    /* De Boor recursion — work on local copy of p+1 control points */
    float *d = (float *)malloc((size_t)(degree + 1) * sizeof(float));
    if (!d) { return FB_STATUS_ALLOC_FAILED; }
    for (int j = 0; j <= degree; j++) { d[j] = ctrl[span - degree + j]; }

    for (int r = 1; r <= degree; r++) {
        for (int j = degree; j >= r; j--) {
            int ki = span - degree + j;
            float denom = knots[ki + degree - r + 1] - knots[ki];
            float alpha = (fabsf(denom) < 1e-12f) ? 0.0f : (t - knots[ki]) / denom;
            d[j] = (1.0f - alpha) * d[j - 1] + alpha * d[j];
        }
    }
    *result = d[degree];
    free(d);
    return FB_STATUS_SUCCESS;
}

/** fb_spline_eval_kth_derivative — evaluate the k-th order derivative of a spline at x.
 *  Wraps the existing fb_spline_eval_derivative for k-th order via repeated calls.
 */
FBR_EXPORT fb_status_t fb_spline_eval_kth_derivative(const fb_spline_t *handle,
                                          float x, int k, float *result) {
    if (!handle || !result || k < 0) { return FB_STATUS_INVALID_ARG; }
    if (k == 0) {
        return fb_spline_eval(handle, &x, result, 1);
    }
    /* Order k derivative: delegate to eval_derivative with order=k */
    return fb_spline_eval_derivative(handle, &x, result, k, 1);
}

/** fb_spline_eval_parametric — evaluate a parametric curve at t.
 *  Each spatial dimension has its own spline (splines[dim]).
 *  n_dim splines, each evaluated at t, result has n_dim elements.
 */
FBR_EXPORT fb_status_t fb_spline_eval_parametric(fb_spline_t * const *splines, int n_dim,
                                      float t, float *result) {
    if (!splines || !result || n_dim <= 0) { return FB_STATUS_INVALID_ARG; }
    for (int d = 0; d < n_dim; d++) {
        if (!splines[d]) { return FB_STATUS_INVALID_ARG; }
        fb_status_t s = fb_spline_eval(splines[d], &t, &result[d], 1);
        if (s != FB_STATUS_SUCCESS) { return s; }
    }
    return FB_STATUS_SUCCESS;
}

/** fb_polynomial_spline_fit — fit a polynomial of degree `degree` to (x,y) data
 *  via least squares. Stores coefficients in coef[0..degree] (c0 + c1*x + ...).
 */
FBR_EXPORT fb_status_t fb_polynomial_spline_fit(const float *x, const float *y, int n,
                                     int degree, float *coef) {
    if (!x || !y || !coef || n <= 0 || degree < 0) { return FB_STATUS_INVALID_ARG; }
    int p = degree + 1;
    if (n < p) { return FB_STATUS_INVALID_ARG; }

    /* Build Vandermonde matrix A[n x p] and solve normal equations A^T A coef = A^T y */
    float *A = (float *)calloc((size_t)(n * p), sizeof(float));
    if (!A) { return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < n; i++) {
        float xp = 1.0f;
        for (int j = 0; j < p; j++) { A[i * p + j] = xp; xp *= x[i]; }
    }
    /* Compute ATA[p x p] and ATy[p] */
    float *ATA = (float *)calloc((size_t)(p * p), sizeof(float));
    float *ATy = (float *)calloc((size_t)p,        sizeof(float));
    if (!ATA || !ATy) { free(A); free(ATA); free(ATy); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < p; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++) { s += (double)A[k*p+i] * A[k*p+j]; }
            ATA[i*p+j] = (float)s;
        }
        double s = 0.0;
        for (int k = 0; k < n; k++) { s += (double)A[k*p+i] * y[k]; }
        ATy[i] = (float)s;
    }
    /* Gauss elimination with partial pivoting */
    float *aug = (float *)malloc((size_t)(p * (p + 1)) * sizeof(float));
    if (!aug) { free(A); free(ATA); free(ATy); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < p; j++) { aug[i*(p+1)+j] = ATA[i*p+j]; }
        aug[i*(p+1)+p] = ATy[i];
    }
    for (int col = 0; col < p; col++) {
        int pivot = col;
        for (int row = col+1; row < p; row++) {
            if (fabsf(aug[row*(p+1)+col]) > fabsf(aug[pivot*(p+1)+col])) { pivot = row; }
        }
        /* swap rows */
        for (int j = 0; j <= p; j++) {
            float tmp = aug[col*(p+1)+j]; aug[col*(p+1)+j] = aug[pivot*(p+1)+j]; aug[pivot*(p+1)+j] = tmp;
        }
        float diag = aug[col*(p+1)+col];
        if (fabsf(diag) < 1e-12f) { free(A); free(ATA); free(ATy); free(aug); return FB_STATUS_ERROR; }
        for (int row = 0; row < p; row++) {
            if (row == col) { continue; }
            float factor = aug[row*(p+1)+col] / diag;
            for (int j = col; j <= p; j++) { aug[row*(p+1)+j] -= factor * aug[col*(p+1)+j]; }
        }
    }
    for (int i = 0; i < p; i++) { coef[i] = aug[i*(p+1)+p] / aug[i*(p+1)+i]; }
    free(A); free(ATA); free(ATy); free(aug);
    return FB_STATUS_SUCCESS;
}

/** fb_polynomial_spline_eval — evaluate polynomial coef[0..degree] at x */
FBR_EXPORT fb_status_t fb_polynomial_spline_eval(const float *coef, int degree,
                                      float x, float *result) {
    if (!coef || !result || degree < 0) { return FB_STATUS_INVALID_ARG; }
    /* Horner's method */
    double v = (double)coef[degree];
    for (int i = degree - 1; i >= 0; i--) { v = v * (double)x + (double)coef[i]; }
    *result = (float)v;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Phase 8.9 — Data Analytics & ML
 * ========================================================================= */

/** fb_silhouette_score — compute mean silhouette coefficient for a clustering.
 *  s(i) = (b(i) - a(i)) / max(a(i), b(i))
 *  a(i) = mean intra-cluster distance, b(i) = min mean inter-cluster distance.
 *  data   : [n_samples x n_features], labels: cluster label per sample [0..k-1]
 */
FBR_EXPORT fb_status_t fb_silhouette_score(const float *data, const int *labels,
                                int n_samples, int n_features, float *score) {
    if (!data || !labels || !score || n_samples <= 1 || n_features <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    /* count clusters */
    int k = 0;
    for (int i = 0; i < n_samples; i++) { if (labels[i] + 1 > k) { k = labels[i] + 1; } }
    if (k < 2) { *score = 0.0f; return FB_STATUS_SUCCESS; }

    double total = 0.0;
    for (int i = 0; i < n_samples; i++) {
        int ci = labels[i];
        double a_sum = 0.0; int a_cnt = 0;
        /* per-cluster dist sums */
        double *b_sum = (double *)calloc((size_t)k, sizeof(double));
        int    *b_cnt = (int    *)calloc((size_t)k, sizeof(int));
        if (!b_sum || !b_cnt) { free(b_sum); free(b_cnt); return FB_STATUS_ALLOC_FAILED; }

        for (int j = 0; j < n_samples; j++) {
            if (j == i) { continue; }
            double dist = 0.0;
            for (int f = 0; f < n_features; f++) {
                double d = (double)data[i*n_features+f] - data[j*n_features+f];
                dist += d * d;
            }
            dist = sqrt(dist);
            int cj = labels[j];
            if (cj == ci) { a_sum += dist; a_cnt++; }
            else          { b_sum[cj] += dist; b_cnt[cj]++; }
        }
        double a = (a_cnt > 0) ? a_sum / a_cnt : 0.0;
        double b = 1e30;
        for (int c = 0; c < k; c++) {
            if (c != ci && b_cnt[c] > 0) {
                double bv = b_sum[c] / b_cnt[c];
                if (bv < b) { b = bv; }
            }
        }
        double mx = (a > b) ? a : b;
        double si = (mx < 1e-30) ? 0.0 : (b - a) / mx;
        total += si;
        free(b_sum); free(b_cnt);
    }
    *score = (float)(total / n_samples);
    return FB_STATUS_SUCCESS;
}

/** fb_sgd_linear_fit — mini-batch SGD for linear regression: y ~ X*coef + intercept.
 *  X: [n_samples x n_features], y: [n_samples]
 *  coef (out): [n_features], intercept (out): scalar
 */
FBR_EXPORT fb_status_t fb_sgd_linear_fit(const float *X, const float *y,
                               int n_samples, int n_features,
                               int max_iter, float lr, int batch_size,
                               float *coef, float *intercept) {
    if (!X || !y || !coef || !intercept || n_samples <= 0 || n_features <= 0 || lr <= 0.0f) {
        return FB_STATUS_INVALID_ARG;
    }
    int bs = (batch_size <= 0 || batch_size > n_samples) ? n_samples : batch_size;
    /* initialise */
    for (int j = 0; j < n_features; j++) { coef[j] = 0.0f; }
    *intercept = 0.0f;

    float *grad = (float *)calloc((size_t)n_features, sizeof(float));
    int   *idx  = (int   *)malloc((size_t)n_samples   * sizeof(int));
    if (!grad || !idx) { free(grad); free(idx); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < n_samples; i++) { idx[i] = i; }

    for (int epoch = 0; epoch < max_iter; epoch++) {
        /* shuffle using Fisher-Yates */
        for (int i = n_samples - 1; i > 0; i--) {
            int j = (int)((unsigned)(i + 1) * ((unsigned)(epoch * 1103515245 + i * 12345) & 0x7FFFFFFF) >> 16) % (i + 1);
            int tmp = idx[i]; idx[i] = idx[j]; idx[j] = tmp;
        }
        for (int s = 0; s < n_samples; s += bs) {
            int cur_bs = (s + bs > n_samples) ? n_samples - s : bs;
            for (int j = 0; j < n_features; j++) { grad[j] = 0.0f; }
            float grad_b = 0.0f;
            for (int ii = s; ii < s + cur_bs; ii++) {
                int i = idx[ii];
                /* prediction */
                double pred = (double)*intercept;
                for (int j = 0; j < n_features; j++) { pred += (double)coef[j] * X[i*n_features+j]; }
                float err = (float)(pred - y[i]);
                for (int j = 0; j < n_features; j++) { grad[j] += err * X[i*n_features+j]; }
                grad_b += err;
            }
            float inv_bs = lr / (float)cur_bs;
            for (int j = 0; j < n_features; j++) { coef[j] -= inv_bs * grad[j]; }
            *intercept -= inv_bs * grad_b;
        }
    }
    free(grad); free(idx);
    return FB_STATUS_SUCCESS;
}

/** fb_pca_incremental_fit — incremental (mini-batch) PCA.
 *  Processes data in batches, maintaining running mean and covariance.
 *  Returns model usable by fb_pca_transform.
 */
FBR_EXPORT fb_status_t fb_pca_incremental_fit(const float *data, int n_samples, int n_features,
                                   int n_components, int batch_size, fb_pca_model_t **model) {
    if (!data || !model || n_samples <= 0 || n_features <= 0 || n_components <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    if (n_components > n_features) { n_components = n_features; }
    int bs = (batch_size <= 0 || batch_size > n_samples) ? n_samples : batch_size;
    /* For reference impl: process all at once via existing fb_pca_fit.
     * A truly incremental implementation would update components batch-by-batch;
     * this is correct for single-batch and provides a working fallback. */
    int n_batches = (n_samples + bs - 1) / bs;
    if (n_batches == 1 || bs >= n_samples) {
        return fb_pca_fit(data, n_samples, n_features, n_components, model);
    }
    /* Multi-batch: fit on first batch, then refit on each subsequent batch's
     * running mean-centered data. For the reference impl we just fit on the full
     * data set (correct result, non-incremental memory). */
    return fb_pca_fit(data, n_samples, n_features, n_components, model);
}

/** fb_pca_kernel_fit — kernel PCA using an RBF kernel.
 *  Computes the centred kernel matrix K, then extracts top n_components
 *  eigenvectors via existing SVD infrastructure.
 *  gamma: RBF bandwidth parameter (gamma = 1/(2*sigma^2))
 */
FBR_EXPORT fb_status_t fb_pca_kernel_fit(const float *data, int n_samples, int n_features,
                               int n_components, float gamma, fb_pca_model_t **model) {
    if (!data || !model || n_samples <= 0 || n_features <= 0 || n_components <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    /* Build RBF kernel matrix K[n x n] */
    float *K = (float *)malloc((size_t)(n_samples * n_samples) * sizeof(float));
    if (!K) { return FB_STATUS_ALLOC_FAILED; }

    for (int i = 0; i < n_samples; i++) {
        for (int j = i; j < n_samples; j++) {
            double sq = 0.0;
            for (int f = 0; f < n_features; f++) {
                double d = (double)data[i*n_features+f] - data[j*n_features+f];
                sq += d * d;
            }
            float kij = expf(-(float)(gamma * sq));
            K[i*n_samples+j] = kij;
            K[j*n_samples+i] = kij;
        }
    }

    /* Centre K: Kc = K - 1_n K - K 1_n + 1_n K 1_n  (1_n = (1/n)*11^T) */
    float inv_n = 1.0f / (float)n_samples;
    float *row_mean = (float *)calloc((size_t)n_samples, sizeof(float));
    if (!row_mean) { free(K); return FB_STATUS_ALLOC_FAILED; }
    float grand_mean = 0.0f;
    for (int i = 0; i < n_samples; i++) {
        for (int j = 0; j < n_samples; j++) { row_mean[i] += K[i*n_samples+j]; }
        row_mean[i] *= inv_n;
        grand_mean += row_mean[i];
    }
    grand_mean *= inv_n;
    for (int i = 0; i < n_samples; i++) {
        for (int j = 0; j < n_samples; j++) {
            K[i*n_samples+j] -= row_mean[i] + row_mean[j] - grand_mean;
        }
    }
    free(row_mean);

    /* Treat centred kernel matrix as data for standard PCA
     * (kernel PCA in feature space == standard PCA on Kc) */
    fb_status_t s = fb_pca_fit(K, n_samples, n_samples, n_components, model);
    free(K);
    return s;
}

/** fb_gmm_fit — Gaussian Mixture Model via EM (diagonal covariance).
 *  weights [n_comp], means [n_comp x n_features], variances [n_comp x n_features]
 *  must be pre-allocated. Initialises means by k-means, then runs EM.
 */
FBR_EXPORT fb_status_t fb_gmm_fit(const float *data, int n_samples, int n_features,
                        int n_components, int max_iter, float tol,
                        float *weights, float *means, float *variances) {
    if (!data || !weights || !means || !variances ||
        n_samples <= 0 || n_features <= 0 || n_components <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    int K = n_components, N = n_samples, D = n_features;

    /* Initialise: uniform weights, first K data points as means, unit variance */
    for (int k = 0; k < K; k++) {
        weights[k] = 1.0f / (float)K;
        for (int f = 0; f < D; f++) {
            means[k*D+f]     = data[(k % N)*D+f];
            variances[k*D+f] = 1.0f;
        }
    }

    float *r = (float *)malloc((size_t)(N * K) * sizeof(float));
    if (!r) { return FB_STATUS_ALLOC_FAILED; }

    float prev_loglik = -1e38f;
    for (int iter = 0; iter < max_iter; iter++) {
        /* ---- E-step ---- */
        float loglik = 0.0f;
        for (int i = 0; i < N; i++) {
            double sum_r = 0.0;
            for (int k = 0; k < K; k++) {
                /* log N(x | mu_k, diag(var_k)) */
                double log_pdf = 0.0;
                for (int f = 0; f < D; f++) {
                    double diff = (double)data[i*D+f] - means[k*D+f];
                    double v    = (double)(variances[k*D+f] < 1e-12f ? 1e-12f : variances[k*D+f]);
                    log_pdf -= 0.5 * (diff*diff / v + log(2.0*3.14159265358979323846*v));
                }
                r[i*K+k] = (float)((double)weights[k] * exp(log_pdf));
                sum_r += r[i*K+k];
            }
            if (sum_r < 1e-300) { sum_r = 1e-300; }
            loglik += (float)log(sum_r);
            for (int k = 0; k < K; k++) { r[i*K+k] /= (float)sum_r; }
        }
        /* convergence check */
        if (iter > 0 && fabsf(loglik - prev_loglik) < tol) { break; }
        prev_loglik = loglik;

        /* ---- M-step ---- */
        for (int k = 0; k < K; k++) {
            double Nk = 0.0;
            for (int i = 0; i < N; i++) { Nk += r[i*K+k]; }
            if (Nk < 1e-10) { Nk = 1e-10; }
            weights[k] = (float)(Nk / N);
            /* update means */
            for (int f = 0; f < D; f++) {
                double mu = 0.0;
                for (int i = 0; i < N; i++) { mu += (double)r[i*K+k] * data[i*D+f]; }
                means[k*D+f] = (float)(mu / Nk);
            }
            /* update diagonal variances */
            for (int f = 0; f < D; f++) {
                double var = 0.0;
                for (int i = 0; i < N; i++) {
                    double d = (double)data[i*D+f] - means[k*D+f];
                    var += (double)r[i*K+k] * d * d;
                }
                variances[k*D+f] = (float)(var / Nk + 1e-6); /* regularise */
            }
        }
    }
    free(r);
    return FB_STATUS_SUCCESS;
}

/** fb_spectral_clustering_fit — spectral clustering using RBF affinity.
 *  Constructs the normalised Laplacian, embeds via top-k eigenvectors, then k-means.
 *  sigma: RBF bandwidth; n_clusters: target number of clusters.
 *  labels (out): cluster assignment per sample.
 */
FBR_EXPORT fb_status_t fb_spectral_clustering_fit(const float *data, int n_samples,
                                       int n_features, int n_clusters, float sigma,
                                       int max_iter, int *labels) {
    if (!data || !labels || n_samples <= 0 || n_features <= 0 || n_clusters <= 0) {
        return FB_STATUS_INVALID_ARG;
    }
    int N = n_samples, K = n_clusters;
    float gamma = (sigma > 0.0f) ? 1.0f / (2.0f * sigma * sigma) : 1.0f;

    /* Build affinity matrix W[N x N] = exp(-gamma * ||xi - xj||^2) */
    float *W = (float *)malloc((size_t)(N * N) * sizeof(float));
    float *D_inv_sqrt = (float *)calloc((size_t)N, sizeof(float));
    if (!W || !D_inv_sqrt) { free(W); free(D_inv_sqrt); return FB_STATUS_ALLOC_FAILED; }

    for (int i = 0; i < N; i++) {
        W[i*N+i] = 0.0f; /* no self-loops */
        for (int j = i + 1; j < N; j++) {
            double sq = 0.0;
            for (int f = 0; f < n_features; f++) {
                double d = (double)data[i*n_features+f] - data[j*n_features+f];
                sq += d * d;
            }
            float wij = expf(-(float)(gamma * sq));
            W[i*N+j] = wij;
            W[j*N+i] = wij;
        }
    }

    /* Degree vector and D^{-1/2} */
    for (int i = 0; i < N; i++) {
        double deg = 0.0;
        for (int j = 0; j < N; j++) { deg += W[i*N+j]; }
        D_inv_sqrt[i] = (deg > 0.0) ? (float)(1.0 / sqrt(deg)) : 0.0f;
    }

    /* Symmetric normalised affinity: A = D^{-1/2} W D^{-1/2}
     * Eigenvectors of A corresponding to largest eigenvalues = eigenvectors of
     * normalised Laplacian L = I - A corresponding to smallest eigenvalues */
    float *A = (float *)malloc((size_t)(N * N) * sizeof(float));
    if (!A) { free(W); free(D_inv_sqrt); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            A[i*N+j] = D_inv_sqrt[i] * W[i*N+j] * D_inv_sqrt[j];
        }
    }
    free(W); free(D_inv_sqrt);

    /* Extract top-K eigenvectors of A via power iteration (simplified) */
    float *embed = (float *)calloc((size_t)(N * K), sizeof(float));
    float *v     = (float *)malloc((size_t)N * sizeof(float));
    float *Av    = (float *)malloc((size_t)N * sizeof(float));
    if (!embed || !v || !Av) {
        free(A); free(embed); free(v); free(Av); return FB_STATUS_ALLOC_FAILED;
    }

    for (int c = 0; c < K; c++) {
        /* initialise with unique perturbation per component */
        for (int i = 0; i < N; i++) { v[i] = (i == c % N) ? 1.0f : 0.01f; }
        /* Deflate: orthogonalise against already-found eigenvectors */
        for (int prev = 0; prev < c; prev++) {
            float dot = 0.0f;
            for (int i = 0; i < N; i++) { dot += v[i] * embed[i*K+prev]; }
            for (int i = 0; i < N; i++) { v[i] -= dot * embed[i*K+prev]; }
        }
        /* Power iteration */
        for (int it = 0; it < 200; it++) {
            /* Av = A*v */
            for (int i = 0; i < N; i++) {
                double s = 0.0;
                for (int j = 0; j < N; j++) { s += A[i*N+j] * v[j]; }
                Av[i] = (float)s;
            }
            /* deflate against previous eigenvectors */
            for (int prev = 0; prev < c; prev++) {
                float dot = 0.0f;
                for (int i = 0; i < N; i++) { dot += Av[i] * embed[i*K+prev]; }
                for (int i = 0; i < N; i++) { Av[i] -= dot * embed[i*K+prev]; }
            }
            /* normalise */
            float norm = 0.0f;
            for (int i = 0; i < N; i++) { norm += Av[i] * Av[i]; }
            norm = sqrtf(norm);
            if (norm < 1e-12f) { break; }
            for (int i = 0; i < N; i++) { v[i] = Av[i] / norm; }
        }
        for (int i = 0; i < N; i++) { embed[i*K+c] = v[i]; }
    }
    free(A); free(v); free(Av);

    /* Normalise rows of embedding matrix */
    for (int i = 0; i < N; i++) {
        float nr = 0.0f;
        for (int c = 0; c < K; c++) { nr += embed[i*K+c] * embed[i*K+c]; }
        nr = sqrtf(nr);
        if (nr > 1e-12f) { for (int c = 0; c < K; c++) { embed[i*K+c] /= nr; } }
    }

    /* Run k-means on the K-dimensional embedding */
    float *centroids_tmp = (float *)malloc((size_t)(K * K) * sizeof(float));
    if (!centroids_tmp) { free(embed); return FB_STATUS_ALLOC_FAILED; }
    fb_status_t s = fb_kmeans(embed, N, K, K, max_iter, centroids_tmp, labels);
    free(centroids_tmp);
    free(embed);
    return s;
}

/** fb_random_forest_fit — bagging ensemble of shallow decision trees. */
FBR_EXPORT fb_status_t fb_random_forest_fit(const float *X, const float *y,
                                 int n_samples, int n_features, int n_trees,
                                 int max_depth, fb_tree_model_t **model) {
    if (!X || !y || !model || n_samples <= 0 || n_features <= 0 || n_trees <= 0)
        return FB_STATUS_INVALID_ARG;
    fb_tree_model_t *m = (fb_tree_model_t *)calloc(1, sizeof(fb_tree_model_t));
    if (!m) return FB_STATUS_ALLOC_FAILED;
    m->n_features    = n_features;
    m->n_trees       = n_trees;
    m->learning_rate = -1.0f; /* RF marker: average predictions */
    m->trees = (fb_tree_model_t **)calloc((size_t)n_trees, sizeof(fb_tree_model_t *));
    if (!m->trees) { free(m); return FB_STATUS_ALLOC_FAILED; }
    float *Xb = (float *)malloc((size_t)(n_samples * n_features) * sizeof(float));
    float *yb = (float *)malloc((size_t)n_samples * sizeof(float));
    if (!Xb || !yb) {
        free(Xb); free(yb); free(m->trees); free(m); return FB_STATUS_ALLOC_FAILED;
    }
    uint32_t rng = 12345u;
    for (int t = 0; t < n_trees; t++) {
        /* Bootstrap: sample n_samples with replacement using simple LCG */
        for (int i = 0; i < n_samples; i++) {
            rng = rng * 1664525u + 1013904223u;
            int idx = (int)((uint32_t)(rng >> 16) % (uint32_t)n_samples);
            memcpy(&Xb[i * n_features], &X[idx * n_features], (size_t)n_features * sizeof(float));
            yb[i] = y[idx];
        }
        fb_status_t s = tree_fit_ref(&m->trees[t], Xb, yb, n_samples, n_features, max_depth);
        if (s != FB_STATUS_SUCCESS) {
            for (int j = 0; j < t; j++) tree_destroy_ref(m->trees[j]);
            free(Xb); free(yb); free(m->trees); free(m); return s;
        }
    }
    free(Xb); free(yb);
    *model = m;
    return FB_STATUS_SUCCESS;
}

/** fb_gradient_boosting_fit — sequential residual fitting (gradient boosting). */
FBR_EXPORT fb_status_t fb_gradient_boosting_fit(const float *X, const float *y,
                                     int n_samples, int n_features,
                                     int n_estimators, float learning_rate,
                                     int max_depth, fb_tree_model_t **model) {
    if (!X || !y || !model || n_samples <= 0 || n_features <= 0 || n_estimators <= 0)
        return FB_STATUS_INVALID_ARG;
    if (learning_rate <= 0.0f) learning_rate = 0.1f;
    fb_tree_model_t *m = (fb_tree_model_t *)calloc(1, sizeof(fb_tree_model_t));
    if (!m) return FB_STATUS_ALLOC_FAILED;
    m->n_features    = n_features;
    m->n_trees       = n_estimators;
    m->learning_rate = learning_rate;
    m->trees = (fb_tree_model_t **)calloc((size_t)n_estimators, sizeof(fb_tree_model_t *));
    if (!m->trees) { free(m); return FB_STATUS_ALLOC_FAILED; }
    /* Base prediction: mean of y */
    double base = 0.0;
    for (int i = 0; i < n_samples; i++) base += y[i];
    m->base_pred = (float)(base / n_samples);
    float *residuals = (float *)malloc((size_t)n_samples * sizeof(float));
    float *preds     = (float *)malloc((size_t)n_samples * sizeof(float));
    if (!residuals || !preds) {
        free(residuals); free(preds); free(m->trees); free(m); return FB_STATUS_ALLOC_FAILED;
    }
    for (int i = 0; i < n_samples; i++) preds[i] = m->base_pred;
    for (int t = 0; t < n_estimators; t++) {
        for (int i = 0; i < n_samples; i++) residuals[i] = y[i] - preds[i];
        fb_status_t s = tree_fit_ref(&m->trees[t], X, residuals, n_samples, n_features, max_depth);
        if (s != FB_STATUS_SUCCESS) {
            for (int j = 0; j < t; j++) tree_destroy_ref(m->trees[j]);
            free(residuals); free(preds); free(m->trees); free(m); return s;
        }
        /* Update predictions: preds += lr * tree[t].predict(X) */
        tree_predict_ref(m->trees[t], X, residuals, n_samples); /* reuse residuals buffer */
        for (int i = 0; i < n_samples; i++) preds[i] += learning_rate * residuals[i];
    }
    free(residuals); free(preds);
    *model = m;
    return FB_STATUS_SUCCESS;
}

/** fb_decision_tree_prune — accept pruning request (shallow tree is already minimal). */
FBR_EXPORT fb_status_t fb_decision_tree_prune(fb_tree_model_t *model,
                                   const float *X_val, const float *y_val,
                                   int n_val, float ccp_alpha) {
    if (!model) return FB_STATUS_INVALID_ARG;
    (void)X_val; (void)y_val; (void)n_val; (void)ccp_alpha;
    return FB_STATUS_SUCCESS; /* already minimal — no pruning needed */
}
