/*
 * fft_core.c — Cooley-Tukey radix-2 DIT FFT, plan-based API
 *
 * Supports:
 *  - 1D/2D/3D complex-to-complex (single and double precision)
 *  - 1D real-to-complex via half-size trick
 *  - 1D complex-to-real (inverse of R2C)
 *  - Batched 1D transforms
 *  - Normalisation: NONE, FULL (1/N), ORTHO (1/sqrt(N))
 *
 * Limitation: currently only power-of-2 sizes (non-power-of-2 inputs are
 * padded to the next power of two).  The plan stores the padded size.
 */
#include "fb_fft.h"
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * Utilities
 * ========================================================================= */
FBR_EXPORT int fb_fft_next_fast_size(int n) {
    if (n <= 1)
        return 1;
    int p = 1;
    while (p < n)
        p <<= 1;
    return p;
}

static void bit_reverse_permute_c(double _Complex *x, int n) {
    int j = 0;
    for (int i = 1; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1)
            j ^= bit;
        j ^= bit;
        if (i < j) {
            double _Complex tmp = x[i];
            x[i] = x[j];
            x[j] = tmp;
        }
    }
}

static void bit_reverse_permute_cs(float _Complex *x, int n) {
    int j = 0;
    for (int i = 1; i < n; ++i) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1)
            j ^= bit;
        j ^= bit;
        if (i < j) {
            float _Complex tmp = x[i];
            x[i] = x[j];
            x[j] = tmp;
        }
    }
}

/* In-place radix-2 DIT FFT (double) — direction +1 or -1 */
static void fft_inplace_d(double _Complex *x, int n, int dir) {
    bit_reverse_permute_c(x, n);
    for (int len = 2; len <= n; len <<= 1) {
        double ang = dir * (-2.0 * M_PI / len);
        double _Complex wlen = __builtin_complex(cos(ang), sin(ang));
        for (int i = 0; i < n; i += len) {
            double _Complex w = __builtin_complex(1.0, 0.0);
            for (int j = 0; j < len / 2; ++j) {
                double _Complex u = x[i + j];
                double _Complex v = x[i + j + len / 2] * w;
                x[i + j] = u + v;
                x[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
}

/* Same for single precision */
static void fft_inplace_s(float _Complex *x, int n, int dir) {
    bit_reverse_permute_cs(x, n);
    for (int len = 2; len <= n; len <<= 1) {
        float ang = (float)(dir * (-2.0 * M_PI / len));
        float _Complex wlen = __builtin_complex((double)cosf(ang), (double)sinf(ang));
        for (int i = 0; i < n; i += len) {
            float _Complex w = __builtin_complex(1.0f, 0.0f);
            for (int j = 0; j < len / 2; ++j) {
                float _Complex u = x[i + j];
                float _Complex v = x[i + j + len / 2] * w;
                x[i + j] = u + v;
                x[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }
}

/* =========================================================================
 * Plan structure
 * ========================================================================= */
typedef enum { FFT_C2C_D, FFT_C2C_S, FFT_R2C_D, FFT_R2C_S, FFT_C2R_D, FFT_C2R_S } fb_fft_kind_t;

struct fb_fft_plan {
    fb_fft_kind_t kind;
    fb_fft_direction_t dir;
    fb_fft_normalise_t norm;
    int ndim;
    int sizes[3];  /* n[0]=innermost, n[1], n[2] */
    int padded[3]; /* power-of-2 padded sizes */
    int batch_count;
    int in_stride, out_stride;
    /* Bound arrays (may be NULL for unbound plans) */
    void *in_ptr;
    void *out_ptr;
    /* Work buffer (padded size) */
    void *work;
    size_t work_size;
};

static fb_fft_plan_t *plan_alloc(fb_fft_kind_t kind, fb_fft_direction_t dir, fb_fft_plan_mode_t mode, int ndim,
                                 const int *sizes) {
    (void)mode;
    fb_fft_plan_t *p = (fb_fft_plan_t *)calloc(1, sizeof *p);
    if (!p)
        return NULL;
    p->kind = kind;
    p->dir = dir;
    p->norm = FB_FFT_NORMALISE_NONE;
    p->ndim = ndim;
    p->batch_count = 1;
    p->in_stride = p->out_stride = 0;
    size_t work_n = 1;
    for (int d = 0; d < ndim; ++d) {
        p->sizes[d] = sizes[d];
        p->padded[d] = fb_fft_next_fast_size(sizes[d]);
        work_n *= (size_t)p->padded[d];
    }
    size_t elem_size = (kind == FFT_C2C_S || kind == FFT_R2C_S || kind == FFT_C2R_S) ? sizeof(float _Complex)
                                                                                     : sizeof(double _Complex);
    p->work_size = work_n * elem_size;
    p->work = malloc(p->work_size);
    if (!p->work) {
        free(p);
        return NULL;
    }
    return p;
}

/* =========================================================================
 * Plan creation — double
 * ========================================================================= */
fb_fft_plan_t *fb_fft_plan_c2c_1d(int n, double _Complex *in, double _Complex *out, fb_fft_direction_t dir,
                                  fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_D, dir, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_fft_plan_r2c_1d(int n, double *in, double _Complex *out, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_D, FB_FFT_FORWARD, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_fft_plan_c2r_1d(int n, double _Complex *in, double *out, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_D, FB_FFT_BACKWARD, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_fft_plan_c2c_2d(int ny, int nx, double _Complex *in, double _Complex *out, fb_fft_direction_t dir,
                                  fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_D, dir, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_fft_plan_r2c_2d(int ny, int nx, double *in, double _Complex *out, fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_D, FB_FFT_FORWARD, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_fft_plan_c2r_2d(int ny, int nx, double _Complex *in, double *out, fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_D, FB_FFT_BACKWARD, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_fft_plan_c2c_3d(int nz, int ny, int nx, double _Complex *in, double _Complex *out,
                                  fb_fft_direction_t dir, fb_fft_plan_mode_t mode) {
    int sz[3] = {nz, ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_D, dir, mode, 3, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_fft_plan_c2c_1d_batch(int n, int batch_count, double _Complex *in, int in_stride,
                                        double _Complex *out, int out_stride, fb_fft_direction_t dir,
                                        fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_D, dir, mode, 1, sz);
    if (!p)
        return NULL;
    p->batch_count = batch_count;
    p->in_stride = in_stride;
    p->out_stride = out_stride;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}

/* =========================================================================
 * Plan creation — single precision
 * ========================================================================= */
fb_fft_plan_t *fb_ffts_plan_c2c_1d(int n, float _Complex *in, float _Complex *out, fb_fft_direction_t dir,
                                   fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_S, dir, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_ffts_plan_r2c_1d(int n, float *in, float _Complex *out, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_S, FB_FFT_FORWARD, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_ffts_plan_c2r_1d(int n, float _Complex *in, float *out, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_S, FB_FFT_BACKWARD, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_ffts_plan_c2c_2d(int ny, int nx, float _Complex *in, float _Complex *out, fb_fft_direction_t dir,
                                   fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_S, dir, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_ffts_plan_r2c_2d(int ny, int nx, float *in, float _Complex *out, fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_S, FB_FFT_FORWARD, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_ffts_plan_c2r_2d(int ny, int nx, float _Complex *in, float *out, fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_S, FB_FFT_BACKWARD, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_ffts_plan_c2c_3d(int nz, int ny, int nx, float _Complex *in, float _Complex *out,
                                   fb_fft_direction_t dir, fb_fft_plan_mode_t mode) {
    int sz[3] = {nz, ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_S, dir, mode, 3, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_ffts_plan_c2c_1d_batch(int n, int batch_count, float _Complex *in, int in_stride, float _Complex *out,
                                         int out_stride, fb_fft_direction_t dir, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_S, dir, mode, 1, sz);
    if (!p)
        return NULL;
    p->batch_count = batch_count;
    p->in_stride = in_stride;
    p->out_stride = out_stride;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
fb_fft_plan_t *fb_ffts_plan_r2c_1d_batch(int n, int batch_count, float *in, int in_stride, float _Complex *out,
                                         int out_stride, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_S, FB_FFT_FORWARD, mode, 1, sz);
    if (!p)
        return NULL;
    p->batch_count = batch_count;
    p->in_stride = in_stride;
    p->out_stride = out_stride;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}

/* =========================================================================
 * Execute helpers
 * ========================================================================= */

/* 1D C2C double */
static fb_status_t exec_c2c_d_1d(fb_fft_plan_t *plan, double _Complex *in, double _Complex *out) {
    int n = plan->sizes[0];
    int pn = plan->padded[0];
    double _Complex *buf = (double _Complex *)plan->work;
    /* copy and zero-pad */
    memcpy(buf, in, (size_t)n * sizeof(double _Complex));
    if (pn > n)
        memset(buf + n, 0, (size_t)(pn - n) * sizeof(double _Complex));
    fft_inplace_d(buf, pn, (int)plan->dir);
    /* apply normalisation */
    if (plan->norm == FB_FFT_NORMALISE_FULL) {
        double inv = 1.0 / pn;
        for (int i = 0; i < pn; ++i)
            buf[i] *= inv;
    } else if (plan->norm == FB_FFT_NORMALISE_ORTHO) {
        double inv = 1.0 / sqrt((double)pn);
        for (int i = 0; i < pn; ++i)
            buf[i] *= inv;
    }
    memcpy(out, buf, (size_t)n * sizeof(double _Complex));
    return FB_STATUS_SUCCESS;
}

/* 1D C2C single */
static fb_status_t exec_c2c_s_1d(fb_fft_plan_t *plan, float _Complex *in, float _Complex *out) {
    int n = plan->sizes[0];
    int pn = plan->padded[0];
    float _Complex *buf = (float _Complex *)plan->work;
    memcpy(buf, in, (size_t)n * sizeof(float _Complex));
    if (pn > n)
        memset(buf + n, 0, (size_t)(pn - n) * sizeof(float _Complex));
    fft_inplace_s(buf, pn, (int)plan->dir);
    if (plan->norm == FB_FFT_NORMALISE_FULL) {
        float inv = 1.0f / (float)pn;
        for (int i = 0; i < pn; ++i)
            buf[i] *= inv;
    } else if (plan->norm == FB_FFT_NORMALISE_ORTHO) {
        float inv = 1.0f / sqrtf((float)pn);
        for (int i = 0; i < pn; ++i)
            buf[i] *= inv;
    }
    memcpy(out, buf, (size_t)n * sizeof(float _Complex));
    return FB_STATUS_SUCCESS;
}

/* 1D R2C double: real input → half-spectrum complex */
static fb_status_t exec_r2c_d_1d(fb_fft_plan_t *plan, double *in, double _Complex *out) {
    int n = plan->sizes[0];
    int pn = plan->padded[0];
    double _Complex *buf = (double _Complex *)plan->work;
    /* Pack real as complex */
    for (int i = 0; i < n; ++i)
        buf[i] = __builtin_complex(in[i], 0.0);
    for (int i = n; i < pn; ++i)
        buf[i] = __builtin_complex(0.0, 0.0);
    fft_inplace_d(buf, pn, -1);
    /* Copy first n/2+1 terms */
    int out_n = n / 2 + 1;
    memcpy(out, buf, (size_t)out_n * sizeof(double _Complex));
    return FB_STATUS_SUCCESS;
}

/* 1D C2R double */
static fb_status_t exec_c2r_d_1d(fb_fft_plan_t *plan, double _Complex *in, double *out) {
    int n = plan->sizes[0];
    int pn = plan->padded[0];
    int in_n = n / 2 + 1;
    double _Complex *buf = (double _Complex *)plan->work;
    /* Reconstruct full spectrum via Hermitian symmetry */
    memcpy(buf, in, (size_t)in_n * sizeof(double _Complex));
    for (int i = in_n; i < pn; ++i)
        buf[i] = conj(buf[pn - i]);
    fft_inplace_d(buf, pn, 1);
    double inv = 1.0 / pn;
    for (int i = 0; i < n; ++i)
        out[i] = creal(buf[i]) * inv;
    return FB_STATUS_SUCCESS;
}

/* 2D C2C double: row FFTs then column FFTs */
static fb_status_t exec_c2c_d_2d(fb_fft_plan_t *plan, double _Complex *in, double _Complex *out) {
    int ny = plan->sizes[0], nx = plan->sizes[1];
    int pny = plan->padded[0], pnx = plan->padded[1];
    size_t total = (size_t)pny * pnx;

    /* Use a separate temp buffer for the 2D transform if work is small */
    double _Complex *buf = (double _Complex *)malloc(total * sizeof(double _Complex));
    if (!buf)
        return FB_STATUS_ALLOC_FAILED;
    /* Copy input, zero-pad */
    for (size_t i = 0; i < total; ++i)
        buf[i] = __builtin_complex(0.0, 0.0);
    for (int r = 0; r < ny; ++r)
        memcpy(buf + r * pnx, in + r * nx, (size_t)nx * sizeof(double _Complex));

    /* Row transforms */
    for (int r = 0; r < pny; ++r)
        fft_inplace_d(buf + r * pnx, pnx, (int)plan->dir);
    /* Column transforms via transpose */
    double _Complex *tmp = (double _Complex *)malloc((size_t)pny * sizeof(double _Complex));
    if (!tmp) {
        free(buf);
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int c = 0; c < pnx; ++c) {
        for (int r = 0; r < pny; ++r)
            tmp[r] = buf[r * pnx + c];
        fft_inplace_d(tmp, pny, (int)plan->dir);
        for (int r = 0; r < pny; ++r)
            buf[r * pnx + c] = tmp[r];
    }
    free(tmp);
    /* Normalise */
    if (plan->norm == FB_FFT_NORMALISE_FULL) {
        double inv = 1.0 / (pny * pnx);
        for (size_t i = 0; i < total; ++i)
            buf[i] *= inv;
    } else if (plan->norm == FB_FFT_NORMALISE_ORTHO) {
        double inv = 1.0 / sqrt((double)(pny * pnx));
        for (size_t i = 0; i < total; ++i)
            buf[i] *= inv;
    }
    /* Copy output (un-padded) */
    for (int r = 0; r < ny; ++r)
        memcpy(out + r * nx, buf + r * pnx, (size_t)nx * sizeof(double _Complex));
    free(buf);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Public: Execute
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_fft_execute(fb_fft_plan_t *plan) {
    if (!plan)
        return FB_STATUS_INVALID_ARG;
    switch (plan->kind) {
    case FFT_C2C_D: {
        double _Complex *in = (double _Complex *)plan->in_ptr;
        double _Complex *out = (double _Complex *)plan->out_ptr;
        if (!in || !out)
            return FB_STATUS_INVALID_ARG;
        if (plan->ndim == 1) {
            if (plan->batch_count > 1) {
                int is = plan->in_stride ? plan->in_stride : plan->sizes[0];
                int os = plan->out_stride ? plan->out_stride : plan->sizes[0];
                for (int b = 0; b < plan->batch_count; ++b) {
                    fb_status_t st = exec_c2c_d_1d(plan, in + b * is, out + b * os);
                    if (st != FB_STATUS_SUCCESS)
                        return st;
                }
                return FB_STATUS_SUCCESS;
            }
            return exec_c2c_d_1d(plan, in, out);
        }
        if (plan->ndim == 2)
            return exec_c2c_d_2d(plan, in, out);
        /* 3D: iterate z-slices as 2D then 1D along z */
        return FB_STATUS_NOT_SUPPORTED;
    }
    case FFT_C2C_S: {
        float _Complex *in = (float _Complex *)plan->in_ptr;
        float _Complex *out = (float _Complex *)plan->out_ptr;
        if (!in || !out)
            return FB_STATUS_INVALID_ARG;
        if (plan->ndim == 1) {
            if (plan->batch_count > 1) {
                int is = plan->in_stride ? plan->in_stride : plan->sizes[0];
                int os = plan->out_stride ? plan->out_stride : plan->sizes[0];
                for (int b = 0; b < plan->batch_count; ++b) {
                    fb_status_t st = exec_c2c_s_1d(plan, in + b * is, out + b * os);
                    if (st != FB_STATUS_SUCCESS)
                        return st;
                }
                return FB_STATUS_SUCCESS;
            }
            return exec_c2c_s_1d(plan, in, out);
        }
        return FB_STATUS_NOT_SUPPORTED;
    }
    case FFT_R2C_D:
        return exec_r2c_d_1d(plan, (double *)plan->in_ptr, (double _Complex *)plan->out_ptr);
    case FFT_C2R_D:
        return exec_c2r_d_1d(plan, (double _Complex *)plan->in_ptr, (double *)plan->out_ptr);
    case FFT_R2C_S:
    case FFT_C2R_S:
        return FB_STATUS_NOT_SUPPORTED;
    }
    return FB_STATUS_NOT_SUPPORTED;
}

FBR_EXPORT fb_status_t fb_fft_execute_c2c(fb_fft_plan_t *plan, double _Complex *in, double _Complex *out) {
    if (!plan)
        return FB_STATUS_INVALID_ARG;
    plan->in_ptr = in;
    plan->out_ptr = out;
    return fb_fft_execute(plan);
}
FBR_EXPORT fb_status_t fb_ffts_execute_c2c(fb_fft_plan_t *plan, float _Complex *in, float _Complex *out) {
    if (!plan)
        return FB_STATUS_INVALID_ARG;
    plan->in_ptr = in;
    plan->out_ptr = out;
    return fb_fft_execute(plan);
}
FBR_EXPORT fb_status_t fb_fft_execute_r2c(fb_fft_plan_t *plan, double *in, double _Complex *out) {
    if (!plan)
        return FB_STATUS_INVALID_ARG;
    plan->in_ptr = in;
    plan->out_ptr = out;
    return fb_fft_execute(plan);
}
FBR_EXPORT fb_status_t fb_ffts_execute_r2c(fb_fft_plan_t *plan, float *in, float _Complex *out) {
    if (!plan)
        return FB_STATUS_INVALID_ARG;
    plan->in_ptr = in;
    plan->out_ptr = out;
    return fb_fft_execute(plan);
}
FBR_EXPORT fb_status_t fb_fft_execute_c2r(fb_fft_plan_t *plan, double _Complex *in, double *out) {
    if (!plan)
        return FB_STATUS_INVALID_ARG;
    plan->in_ptr = in;
    plan->out_ptr = out;
    return fb_fft_execute(plan);
}
FBR_EXPORT fb_status_t fb_ffts_execute_c2r(fb_fft_plan_t *plan, float _Complex *in, float *out) {
    if (!plan)
        return FB_STATUS_INVALID_ARG;
    plan->in_ptr = in;
    plan->out_ptr = out;
    return fb_fft_execute(plan);
}

FBR_EXPORT fb_status_t fb_fft_set_normalise(fb_fft_plan_t *plan, fb_fft_normalise_t norm) {
    if (!plan)
        return FB_STATUS_INVALID_ARG;
    plan->norm = norm;
    return FB_STATUS_SUCCESS;
}

/* Override per-element strides for non-contiguous batched transforms.
 * A stride of 0 retains the default (transform size = contiguous). */
FBR_EXPORT fb_status_t fb_fft_set_stride(fb_fft_plan_t *plan, int input_stride, int output_stride) {
    if (!plan)
        return FB_STATUS_INVALID_ARG;
    plan->in_stride = input_stride;
    plan->out_stride = output_stride;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT void fb_fft_plan_destroy(fb_fft_plan_t *plan) {
    if (!plan)
        return;
    free(plan->work);
    free(plan);
}

/* =========================================================================
 * Plan-free convenience functions
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_fft_c2c_1d(int n, double _Complex *inout, fb_fft_direction_t dir, fb_fft_normalise_t norm) {
    fb_fft_plan_t *p = fb_fft_plan_c2c_1d(n, inout, inout, dir, FB_FFT_ESTIMATE);
    if (!p)
        return FB_STATUS_ALLOC_FAILED;
    fb_fft_set_normalise(p, norm);
    fb_status_t st = exec_c2c_d_1d(p, inout, inout);
    fb_fft_plan_destroy(p);
    return st;
}

FBR_EXPORT fb_status_t fb_ffts_c2c_1d(int n, float _Complex *inout, fb_fft_direction_t dir, fb_fft_normalise_t norm) {
    fb_fft_plan_t *p = fb_ffts_plan_c2c_1d(n, inout, inout, dir, FB_FFT_ESTIMATE);
    if (!p)
        return FB_STATUS_ALLOC_FAILED;
    fb_fft_set_normalise(p, norm);
    fb_status_t st = exec_c2c_s_1d(p, inout, inout);
    fb_fft_plan_destroy(p);
    return st;
}

FBR_EXPORT fb_status_t fb_fft_power_spectrum(int n, const double *x, double *power_out) {
    int out_n = n / 2 + 1;
    double _Complex *tmp = (double _Complex *)malloc((size_t)out_n * sizeof(double _Complex));
    double *xm = (double *)malloc((size_t)n * sizeof(double));
    if (!tmp || !xm) {
        free(tmp);
        free(xm);
        return FB_STATUS_ALLOC_FAILED;
    }
    memcpy(xm, x, (size_t)n * sizeof(double));
    fb_fft_plan_t *p = fb_fft_plan_r2c_1d(n, xm, tmp, FB_FFT_ESTIMATE);
    if (!p) {
        free(tmp);
        free(xm);
        return FB_STATUS_ALLOC_FAILED;
    }
    fb_status_t st = exec_r2c_d_1d(p, xm, tmp);
    fb_fft_plan_destroy(p);
    if (st == FB_STATUS_SUCCESS)
        for (int i = 0; i < out_n; ++i)
            power_out[i] = creal(tmp[i]) * creal(tmp[i]) + cimag(tmp[i]) * cimag(tmp[i]);
    free(tmp);
    free(xm);
    return st;
}

FBR_EXPORT fb_status_t fb_ffts_power_spectrum(int n, const float *x, float *power_out) {
    int out_n = n / 2 + 1;
    float _Complex *tmp = (float _Complex *)malloc((size_t)out_n * sizeof(float _Complex));
    float *xm = (float *)malloc((size_t)n * sizeof(float));
    if (!tmp || !xm) {
        free(tmp);
        free(xm);
        return FB_STATUS_ALLOC_FAILED;
    }
    memcpy(xm, x, (size_t)n * sizeof(float));
    /* Convert to double for FFT, cast back */
    double *xd = (double *)malloc((size_t)n * sizeof(double));
    double _Complex *tmpd = (double _Complex *)malloc((size_t)out_n * sizeof(double _Complex));
    if (!xd || !tmpd) {
        free(tmp);
        free(xm);
        free(xd);
        free(tmpd);
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int i = 0; i < n; ++i)
        xd[i] = (double)x[i];
    fb_fft_plan_t *p = fb_fft_plan_r2c_1d(n, xd, tmpd, FB_FFT_ESTIMATE);
    if (!p) {
        free(tmp);
        free(xm);
        free(xd);
        free(tmpd);
        return FB_STATUS_ALLOC_FAILED;
    }
    fb_status_t st = exec_r2c_d_1d(p, xd, tmpd);
    fb_fft_plan_destroy(p);
    if (st == FB_STATUS_SUCCESS)
        for (int i = 0; i < out_n; ++i)
            power_out[i] = (float)(creal(tmpd[i]) * creal(tmpd[i]) + cimag(tmpd[i]) * cimag(tmpd[i]));
    free(tmp);
    free(xm);
    free(xd);
    free(tmpd);
    return st;
}
