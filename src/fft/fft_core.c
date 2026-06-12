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

static int fft_mirror_index(int index, int size) {
    return index == 0 ? 0 : size - index;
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

static int fb_fft_plan_sizes_valid(int ndim, const int *sizes) {
    if (ndim <= 0 || ndim > 3 || !sizes) {
        return 0;
    }
    for (int dim = 0; dim < ndim; ++dim) {
        if (sizes[dim] <= 0) {
            return 0;
        }
    }
    return 1;
}

static int fb_fft_batch_args_valid(int batch_count, int in_stride, int out_stride) {
    return batch_count > 0 && in_stride >= 0 && out_stride >= 0;
}

static fb_fft_plan_t *plan_alloc(fb_fft_kind_t kind, fb_fft_direction_t dir, fb_fft_plan_mode_t mode, int ndim,
                                 const int *sizes) {
    (void)mode;
    if (!fb_fft_plan_sizes_valid(ndim, sizes)) {
        return NULL;
    }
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
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2c_1d(int n, double _Complex *in, double _Complex *out, fb_fft_direction_t dir,
                                  fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_D, dir, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_r2c_1d(int n, double *in, double _Complex *out, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_D, FB_FFT_FORWARD, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2r_1d(int n, double _Complex *in, double *out, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_D, FB_FFT_BACKWARD, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2c_2d(int ny, int nx, double _Complex *in, double _Complex *out, fb_fft_direction_t dir,
                                  fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_D, dir, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_r2c_2d(int ny, int nx, double *in, double _Complex *out, fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_D, FB_FFT_FORWARD, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2r_2d(int ny, int nx, double _Complex *in, double *out, fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_D, FB_FFT_BACKWARD, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2c_3d(int nz, int ny, int nx, double _Complex *in, double _Complex *out,
                                  fb_fft_direction_t dir, fb_fft_plan_mode_t mode) {
    int sz[3] = {nz, ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_D, dir, mode, 3, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_r2c_3d(int nz, int ny, int nx, double *in, double _Complex *out,
                                  fb_fft_plan_mode_t mode) {
    int sz[3] = {nz, ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_D, FB_FFT_FORWARD, mode, 3, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2r_3d(int nz, int ny, int nx, double _Complex *in, double *out,
                                  fb_fft_plan_mode_t mode) {
    int sz[3] = {nz, ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_D, FB_FFT_BACKWARD, mode, 3, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2c_1d_batch(int n, int batch_count, double _Complex *in, int in_stride,
                                        double _Complex *out, int out_stride, fb_fft_direction_t dir,
                                        fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    if (!fb_fft_batch_args_valid(batch_count, in_stride, out_stride)) {
        return NULL;
    }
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
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2c_1d(int n, float _Complex *in, float _Complex *out, fb_fft_direction_t dir,
                                   fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_S, dir, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_r2c_1d(int n, float *in, float _Complex *out, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_S, FB_FFT_FORWARD, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2r_1d(int n, float _Complex *in, float *out, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_S, FB_FFT_BACKWARD, mode, 1, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2c_2d(int ny, int nx, float _Complex *in, float _Complex *out, fb_fft_direction_t dir,
                                   fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_S, dir, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_r2c_2d(int ny, int nx, float *in, float _Complex *out, fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_S, FB_FFT_FORWARD, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2r_2d(int ny, int nx, float _Complex *in, float *out, fb_fft_plan_mode_t mode) {
    int sz[2] = {ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_S, FB_FFT_BACKWARD, mode, 2, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2c_3d(int nz, int ny, int nx, float _Complex *in, float _Complex *out,
                                   fb_fft_direction_t dir, fb_fft_plan_mode_t mode) {
    int sz[3] = {nz, ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2C_S, dir, mode, 3, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_r2c_3d(int nz, int ny, int nx, float *in, float _Complex *out,
                                   fb_fft_plan_mode_t mode) {
    int sz[3] = {nz, ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_R2C_S, FB_FFT_FORWARD, mode, 3, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2r_3d(int nz, int ny, int nx, float _Complex *in, float *out,
                                   fb_fft_plan_mode_t mode) {
    int sz[3] = {nz, ny, nx};
    fb_fft_plan_t *p = plan_alloc(FFT_C2R_S, FB_FFT_BACKWARD, mode, 3, sz);
    if (!p)
        return NULL;
    p->in_ptr = in;
    p->out_ptr = out;
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2c_1d_batch(int n, int batch_count, float _Complex *in, int in_stride, float _Complex *out,
                                         int out_stride, fb_fft_direction_t dir, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    if (!fb_fft_batch_args_valid(batch_count, in_stride, out_stride)) {
        return NULL;
    }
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
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_r2c_1d_batch(int n, int batch_count, float *in, int in_stride, float _Complex *out,
                                         int out_stride, fb_fft_plan_mode_t mode) {
    int sz[1] = {n};
    if (!fb_fft_batch_args_valid(batch_count, in_stride, out_stride)) {
        return NULL;
    }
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

/* 1D R2C single: real input → half-spectrum complex */
static fb_status_t exec_r2c_s_1d(fb_fft_plan_t *plan, float *in, float _Complex *out) {
    int n = plan->sizes[0];
    int pn = plan->padded[0];
    float _Complex *buf = (float _Complex *)plan->work;
    for (int i = 0; i < n;  ++i) buf[i] = __builtin_complex(in[i], 0.0f);
    for (int i = n; i < pn; ++i) buf[i] = __builtin_complex(0.0f, 0.0f);
    fft_inplace_s(buf, pn, -1);
    int out_n = n / 2 + 1;
    memcpy(out, buf, (size_t)out_n * sizeof(float _Complex));
    return FB_STATUS_SUCCESS;
}

/* 1D C2R single */
static fb_status_t exec_c2r_s_1d(fb_fft_plan_t *plan, float _Complex *in, float *out) {
    int n = plan->sizes[0];
    int pn = plan->padded[0];
    int in_n = n / 2 + 1;
    float _Complex *buf = (float _Complex *)plan->work;
    memcpy(buf, in, (size_t)in_n * sizeof(float _Complex));
    for (int i = in_n; i < pn; ++i) buf[i] = conjf(buf[pn - i]);
    fft_inplace_s(buf, pn, 1);
    float inv = 1.0f / (float)pn;
    for (int i = 0; i < n; ++i) out[i] = crealf(buf[i]) * inv;
    return FB_STATUS_SUCCESS;
}

/* 2D C2C single: row FFTs then column FFTs */
static fb_status_t exec_c2c_s_2d(fb_fft_plan_t *plan, float _Complex *in, float _Complex *out) {
    int ny = plan->sizes[0], nx = plan->sizes[1];
    int pny = plan->padded[0], pnx = plan->padded[1];
    size_t total = (size_t)pny * pnx;
    float _Complex *buf = (float _Complex *)malloc(total * sizeof(float _Complex));
    if (!buf) return FB_STATUS_ALLOC_FAILED;
    for (size_t i = 0; i < total; ++i) buf[i] = __builtin_complex(0.0f, 0.0f);
    for (int r = 0; r < ny; ++r)
        memcpy(buf + r * pnx, in + r * nx, (size_t)nx * sizeof(float _Complex));
    for (int r = 0; r < pny; ++r) fft_inplace_s(buf + r * pnx, pnx, (int)plan->dir);
    float _Complex *tmp = (float _Complex *)malloc((size_t)pny * sizeof(float _Complex));
    if (!tmp) { free(buf); return FB_STATUS_ALLOC_FAILED; }
    for (int c = 0; c < pnx; ++c) {
        for (int r = 0; r < pny; ++r) tmp[r] = buf[r * pnx + c];
        fft_inplace_s(tmp, pny, (int)plan->dir);
        for (int r = 0; r < pny; ++r) buf[r * pnx + c] = tmp[r];
    }
    free(tmp);
    if (plan->norm == FB_FFT_NORMALISE_FULL) {
        float inv = 1.0f / (float)(pny * pnx);
        for (size_t i = 0; i < total; ++i) buf[i] *= inv;
    } else if (plan->norm == FB_FFT_NORMALISE_ORTHO) {
        float inv = 1.0f / sqrtf((float)(pny * pnx));
        for (size_t i = 0; i < total; ++i) buf[i] *= inv;
    }
    for (int r = 0; r < ny; ++r)
        memcpy(out + r * nx, buf + r * pnx, (size_t)nx * sizeof(float _Complex));
    free(buf);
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

static fb_status_t exec_c2c_d_3d(fb_fft_plan_t *plan, double _Complex *in, double _Complex *out) {
    int nz = plan->sizes[0], ny = plan->sizes[1], nx = plan->sizes[2];

    for (int z = 0; z < nz; ++z) {
        fb_fft_plan_t slice = *plan;
        slice.ndim = 2;
        slice.sizes[0] = ny;
        slice.sizes[1] = nx;
        slice.padded[0] = plan->padded[1];
        slice.padded[1] = plan->padded[2];
        fb_status_t st = exec_c2c_d_2d(&slice, in + (size_t)z * ny * nx, out + (size_t)z * ny * nx);
        if (st != FB_STATUS_SUCCESS) {
            return st;
        }
    }

    double _Complex *tmp = (double _Complex *)malloc((size_t)nz * sizeof(double _Complex));
    if (!tmp) {
        return FB_STATUS_ALLOC_FAILED;
    }

    for (int yx = 0; yx < ny * nx; ++yx) {
        for (int z = 0; z < nz; ++z) {
            tmp[z] = out[(size_t)z * ny * nx + yx];
        }
        fft_inplace_d(tmp, nz, (int)plan->dir);
        for (int z = 0; z < nz; ++z) {
            out[(size_t)z * ny * nx + yx] = tmp[z];
        }
    }

    free(tmp);
    return FB_STATUS_SUCCESS;
}

static fb_status_t exec_c2c_s_3d(fb_fft_plan_t *plan, float _Complex *in, float _Complex *out) {
    int nz = plan->sizes[0], ny = plan->sizes[1], nx = plan->sizes[2];

    for (int z = 0; z < nz; ++z) {
        fb_fft_plan_t slice = *plan;
        slice.ndim = 2;
        slice.sizes[0] = ny;
        slice.sizes[1] = nx;
        slice.padded[0] = plan->padded[1];
        slice.padded[1] = plan->padded[2];
        fb_status_t st = exec_c2c_s_2d(&slice, in + (size_t)z * ny * nx, out + (size_t)z * ny * nx);
        if (st != FB_STATUS_SUCCESS) {
            return st;
        }
    }

    float _Complex *tmp = (float _Complex *)malloc((size_t)nz * sizeof(float _Complex));
    if (!tmp) {
        return FB_STATUS_ALLOC_FAILED;
    }

    for (int yx = 0; yx < ny * nx; ++yx) {
        for (int z = 0; z < nz; ++z) {
            tmp[z] = out[(size_t)z * ny * nx + yx];
        }
        fft_inplace_s(tmp, nz, (int)plan->dir);
        for (int z = 0; z < nz; ++z) {
            out[(size_t)z * ny * nx + yx] = tmp[z];
        }
    }

    free(tmp);
    return FB_STATUS_SUCCESS;
}

static fb_status_t exec_c2r_d_2d(fb_fft_plan_t *plan, double _Complex *in, double *out) {
    int ny = plan->sizes[0], nx = plan->sizes[1];
    int in_nx = nx / 2 + 1;
    int pny = plan->padded[0], pnx = plan->padded[1];
    size_t total = (size_t)ny * nx;
    double _Complex *full = (double _Complex *)calloc(total, sizeof(double _Complex));
    double _Complex *tmp = (double _Complex *)malloc(total * sizeof(double _Complex));
    if (!full || !tmp) {
        free(full);
        free(tmp);
        return FB_STATUS_ALLOC_FAILED;
    }

    for (int row = 0; row < ny; ++row) {
        memcpy(full + (size_t)row * nx, in + (size_t)row * in_nx, (size_t)in_nx * sizeof(double _Complex));
    }
    for (int row = 0; row < ny; ++row) {
        int mirror_row = fft_mirror_index(row, ny);
        for (int col = in_nx; col < nx; ++col) {
            int mirror_col = nx - col;
            full[(size_t)row * nx + col] = conj(full[(size_t)mirror_row * nx + mirror_col]);
        }
    }

    fb_fft_plan_t inverse = *plan;
    inverse.kind = FFT_C2C_D;
    inverse.dir = FB_FFT_BACKWARD;
    inverse.norm = FB_FFT_NORMALISE_NONE;
    fb_status_t st = exec_c2c_d_2d(&inverse, full, tmp);
    if (st == FB_STATUS_SUCCESS) {
        double inv = 1.0 / (double)(pny * pnx);
        for (size_t index = 0; index < total; ++index) {
            out[index] = creal(tmp[index]) * inv;
        }
    }

    free(full);
    free(tmp);
    return st;
}

static fb_status_t exec_c2r_s_2d(fb_fft_plan_t *plan, float _Complex *in, float *out) {
    int ny = plan->sizes[0], nx = plan->sizes[1];
    int in_nx = nx / 2 + 1;
    int pny = plan->padded[0], pnx = plan->padded[1];
    size_t total = (size_t)ny * nx;
    float _Complex *full = (float _Complex *)calloc(total, sizeof(float _Complex));
    float _Complex *tmp = (float _Complex *)malloc(total * sizeof(float _Complex));
    if (!full || !tmp) {
        free(full);
        free(tmp);
        return FB_STATUS_ALLOC_FAILED;
    }

    for (int row = 0; row < ny; ++row) {
        memcpy(full + (size_t)row * nx, in + (size_t)row * in_nx, (size_t)in_nx * sizeof(float _Complex));
    }
    for (int row = 0; row < ny; ++row) {
        int mirror_row = fft_mirror_index(row, ny);
        for (int col = in_nx; col < nx; ++col) {
            int mirror_col = nx - col;
            full[(size_t)row * nx + col] = conjf(full[(size_t)mirror_row * nx + mirror_col]);
        }
    }

    fb_fft_plan_t inverse = *plan;
    inverse.kind = FFT_C2C_S;
    inverse.dir = FB_FFT_BACKWARD;
    inverse.norm = FB_FFT_NORMALISE_NONE;
    fb_status_t st = exec_c2c_s_2d(&inverse, full, tmp);
    if (st == FB_STATUS_SUCCESS) {
        float inv = 1.0f / (float)(pny * pnx);
        for (size_t index = 0; index < total; ++index) {
            out[index] = crealf(tmp[index]) * inv;
        }
    }

    free(full);
    free(tmp);
    return st;
}

static fb_status_t exec_c2r_d_3d(fb_fft_plan_t *plan, double _Complex *in, double *out) {
    int nz = plan->sizes[0], ny = plan->sizes[1], nx = plan->sizes[2];
    int in_nx = nx / 2 + 1;
    int pnz = plan->padded[0], pny = plan->padded[1], pnx = plan->padded[2];
    size_t total = (size_t)nz * ny * nx;
    double _Complex *full = (double _Complex *)calloc(total, sizeof(double _Complex));
    double _Complex *tmp = (double _Complex *)malloc(total * sizeof(double _Complex));
    if (!full || !tmp) {
        free(full);
        free(tmp);
        return FB_STATUS_ALLOC_FAILED;
    }

    for (int z = 0; z < nz; ++z) {
        for (int row = 0; row < ny; ++row) {
            size_t packed_offset = ((size_t)z * ny + row) * in_nx;
            size_t full_offset = ((size_t)z * ny + row) * nx;
            memcpy(full + full_offset, in + packed_offset, (size_t)in_nx * sizeof(double _Complex));
        }
    }
    for (int z = 0; z < nz; ++z) {
        int mirror_z = fft_mirror_index(z, nz);
        for (int row = 0; row < ny; ++row) {
            int mirror_row = fft_mirror_index(row, ny);
            for (int col = in_nx; col < nx; ++col) {
                int mirror_col = nx - col;
                size_t dst = ((size_t)z * ny + row) * nx + col;
                size_t src = ((size_t)mirror_z * ny + mirror_row) * nx + mirror_col;
                full[dst] = conj(full[src]);
            }
        }
    }

    fb_fft_plan_t inverse = *plan;
    inverse.kind = FFT_C2C_D;
    inverse.dir = FB_FFT_BACKWARD;
    inverse.norm = FB_FFT_NORMALISE_NONE;
    fb_status_t st = exec_c2c_d_3d(&inverse, full, tmp);
    if (st == FB_STATUS_SUCCESS) {
        double inv = 1.0 / (double)(pnz * pny * pnx);
        for (size_t index = 0; index < total; ++index) {
            out[index] = creal(tmp[index]) * inv;
        }
    }

    free(full);
    free(tmp);
    return st;
}

static fb_status_t exec_c2r_s_3d(fb_fft_plan_t *plan, float _Complex *in, float *out) {
    int nz = plan->sizes[0], ny = plan->sizes[1], nx = plan->sizes[2];
    int in_nx = nx / 2 + 1;
    int pnz = plan->padded[0], pny = plan->padded[1], pnx = plan->padded[2];
    size_t total = (size_t)nz * ny * nx;
    float _Complex *full = (float _Complex *)calloc(total, sizeof(float _Complex));
    float _Complex *tmp = (float _Complex *)malloc(total * sizeof(float _Complex));
    if (!full || !tmp) {
        free(full);
        free(tmp);
        return FB_STATUS_ALLOC_FAILED;
    }

    for (int z = 0; z < nz; ++z) {
        for (int row = 0; row < ny; ++row) {
            size_t packed_offset = ((size_t)z * ny + row) * in_nx;
            size_t full_offset = ((size_t)z * ny + row) * nx;
            memcpy(full + full_offset, in + packed_offset, (size_t)in_nx * sizeof(float _Complex));
        }
    }
    for (int z = 0; z < nz; ++z) {
        int mirror_z = fft_mirror_index(z, nz);
        for (int row = 0; row < ny; ++row) {
            int mirror_row = fft_mirror_index(row, ny);
            for (int col = in_nx; col < nx; ++col) {
                int mirror_col = nx - col;
                size_t dst = ((size_t)z * ny + row) * nx + col;
                size_t src = ((size_t)mirror_z * ny + mirror_row) * nx + mirror_col;
                full[dst] = conjf(full[src]);
            }
        }
    }

    fb_fft_plan_t inverse = *plan;
    inverse.kind = FFT_C2C_S;
    inverse.dir = FB_FFT_BACKWARD;
    inverse.norm = FB_FFT_NORMALISE_NONE;
    fb_status_t st = exec_c2c_s_3d(&inverse, full, tmp);
    if (st == FB_STATUS_SUCCESS) {
        float inv = 1.0f / (float)(pnz * pny * pnx);
        for (size_t index = 0; index < total; ++index) {
            out[index] = crealf(tmp[index]) * inv;
        }
    }

    free(full);
    free(tmp);
    return st;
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
        if (plan->ndim == 3)
            return exec_c2c_d_3d(plan, in, out);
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
        if (plan->ndim == 2)
            return exec_c2c_s_2d(plan, in, out);
        if (plan->ndim == 3)
            return exec_c2c_s_3d(plan, in, out);
        return FB_STATUS_NOT_SUPPORTED;
    }
    case FFT_R2C_D:
        if (!plan->in_ptr || !plan->out_ptr)
            return FB_STATUS_INVALID_ARG;
        return exec_r2c_d_1d(plan, (double *)plan->in_ptr, (double _Complex *)plan->out_ptr);
    case FFT_C2R_D:
        if (!plan->in_ptr || !plan->out_ptr)
            return FB_STATUS_INVALID_ARG;
        if (plan->ndim == 1)
            return exec_c2r_d_1d(plan, (double _Complex *)plan->in_ptr, (double *)plan->out_ptr);
        if (plan->ndim == 2)
            return exec_c2r_d_2d(plan, (double _Complex *)plan->in_ptr, (double *)plan->out_ptr);
        if (plan->ndim == 3)
            return exec_c2r_d_3d(plan, (double _Complex *)plan->in_ptr, (double *)plan->out_ptr);
        return FB_STATUS_NOT_SUPPORTED;
    case FFT_R2C_S:
        if (!plan->in_ptr || !plan->out_ptr)
            return FB_STATUS_INVALID_ARG;
        if (plan->batch_count > 1) {
            int is = plan->in_stride ? plan->in_stride : plan->sizes[0];
            int os = plan->out_stride ? plan->out_stride : (plan->sizes[0] / 2 + 1);
            for (int b = 0; b < plan->batch_count; ++b) {
                fb_status_t st =
                    exec_r2c_s_1d(plan, (float *)plan->in_ptr + b * is, (float _Complex *)plan->out_ptr + b * os);
                if (st != FB_STATUS_SUCCESS)
                    return st;
            }
            return FB_STATUS_SUCCESS;
        }
        return exec_r2c_s_1d(plan, (float *)plan->in_ptr, (float _Complex *)plan->out_ptr);
    case FFT_C2R_S:
        if (!plan->in_ptr || !plan->out_ptr)
            return FB_STATUS_INVALID_ARG;
        if (plan->ndim == 1)
            return exec_c2r_s_1d(plan, (float _Complex *)plan->in_ptr, (float *)plan->out_ptr);
        if (plan->ndim == 2)
            return exec_c2r_s_2d(plan, (float _Complex *)plan->in_ptr, (float *)plan->out_ptr);
        if (plan->ndim == 3)
            return exec_c2r_s_3d(plan, (float _Complex *)plan->in_ptr, (float *)plan->out_ptr);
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

/* =========================================================================
 * Phase 8.3 Extensions: Bluestein, N-D plans, chirp-z, correlations, convolution
 * ========================================================================= */

/* Next power of 2 >= n (internal helper) */
static int next_pow2(int n) {
    int p = 1;
    while (p < n) p <<= 1;
    return p;
}

/* -------------------------------------------------------------------
 * Bluestein chirp-z based FFT for arbitrary-length sequences (double)
 * Algorithm:
 *   X[k] = sum_{n=0}^{N-1} x[n] * W^{kn}     where W = e^{-2pi*i/N}
 *   Use identity kn = -(k-n)^2/2 + k^2/2 + n^2/2
 *   => X[k] = W^{k^2/2} * sum_n [x[n]*W^{n^2/2}] * W^{-(k-n)^2/2}
 *   The inner sum is a convolution -> pad to power-of-2, use radix-2 FFT
 * ------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_fft_bluestein_c2c(int n, double _Complex *inout,
                                             fb_fft_direction_t dir,
                                             fb_fft_normalise_t norm) {
    if (n <= 0 || !inout) return FB_STATUS_INVALID_ARG;
    if (n == 1) return FB_STATUS_SUCCESS;

    /* If power-of-2, delegate to standard radix-2 */
    if ((n & (n - 1)) == 0) return fb_fft_c2c_1d(n, inout, dir, norm);

    double sign = (dir == FB_FFT_FORWARD) ? -1.0 : 1.0;
    int m = next_pow2(2 * n - 1);   /* convolution length */

    double _Complex *a = (double _Complex *)calloc((size_t)m, sizeof(double _Complex));
    double _Complex *b = (double _Complex *)calloc((size_t)m, sizeof(double _Complex));
    if (!a || !b) { free(a); free(b); return FB_STATUS_ALLOC_FAILED; }

    const double pi = 3.14159265358979323846;
    /* Build chirp twiddles: chirp[j] = exp(sign * i*pi*j*j / n) */
    /* a[j] = x[j] * exp(sign * i*pi*j*j / n) */
    for (int j = 0; j < n; j++) {
        double ang = sign * pi * (double)j * (double)j / (double)n;
        double _Complex tw = cos(ang) + sin(ang) * _Complex_I;
        a[j] = inout[j] * tw;
    }
    /* b[0] = exp(-sign * i*pi*0/n) = 1; b[j] = exp(-sign*i*pi*j^2/n) */
    for (int j = 0; j < n; j++) {
        double ang = -sign * pi * (double)j * (double)j / (double)n;
        b[j] = cos(ang) + sin(ang) * _Complex_I;
        if (j > 0) b[m - j] = b[j];   /* symmetric fill for convolution */
    }

    /* FFT a and b (in-place, size m, power-of-2) */
    fb_fft_c2c_1d(m, a, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    fb_fft_c2c_1d(m, b, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);

    /* Multiply in frequency domain */
    for (int j = 0; j < m; j++) a[j] *= b[j];

    /* IFFT */
    fb_fft_c2c_1d(m, a, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);

    /* Multiply output by chirp and copy back */
    for (int k = 0; k < n; k++) {
        double ang = sign * pi * (double)k * (double)k / (double)n;
        double _Complex tw = cos(ang) + sin(ang) * _Complex_I;
        inout[k] = a[k] * tw;
    }

    /* Apply normalisation */
    if (norm == FB_FFT_NORMALISE_FULL && dir == FB_FFT_BACKWARD) {
        for (int k = 0; k < n; k++) inout[k] /= (double)n;
    } else if (norm == FB_FFT_NORMALISE_ORTHO) {
        double s = 1.0 / sqrt((double)n);
        for (int k = 0; k < n; k++) inout[k] *= s;
    }

    free(a);
    free(b);
    return FB_STATUS_SUCCESS;
}

/* Single-precision Bluestein C2C */
FBR_EXPORT fb_status_t fb_ffts_bluestein_c2c(int n, float _Complex *inout,
                                              fb_fft_direction_t dir,
                                              fb_fft_normalise_t norm) {
    if (n <= 0 || !inout) return FB_STATUS_INVALID_ARG;
    /* Promote to double, run, demote */
    double _Complex *buf = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    if (!buf) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; i++) buf[i] = (double)crealf(inout[i]) + (double)cimagf(inout[i]) * _Complex_I;
    fb_status_t st = fb_fft_bluestein_c2c(n, buf, dir, norm);
    for (int i = 0; i < n; i++) inout[i] = (float)creal(buf[i]) + (float)cimag(buf[i]) * _Complex_I;
    free(buf);
    return st;
}

/* Bluestein-based R2C (double) */
FBR_EXPORT fb_status_t fb_fft_bluestein_r2c(int n, const double *in, double _Complex *out) {
    if (n <= 0 || !in || !out) return FB_STATUS_INVALID_ARG;
    double _Complex *tmp = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    if (!tmp) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; i++) tmp[i] = in[i];
    fb_status_t st = fb_fft_bluestein_c2c(n, tmp, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    int out_n = n / 2 + 1;
    for (int i = 0; i < out_n; i++) out[i] = tmp[i];
    free(tmp);
    return st;
}

/* Bluestein-based R2C (single) */
FBR_EXPORT fb_status_t fb_ffts_bluestein_r2c(int n, const float *in, float _Complex *out) {
    if (n <= 0 || !in || !out) return FB_STATUS_INVALID_ARG;
    float _Complex *tmp = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    if (!tmp) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; i++) tmp[i] = in[i];
    fb_status_t st = fb_ffts_bluestein_c2c(n, tmp, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    int out_n = n / 2 + 1;
    for (int i = 0; i < out_n; i++) out[i] = tmp[i];
    free(tmp);
    return st;
}

/* -------------------------------------------------------------------
 * Chirp-Z Transform (generalised FFT): compute M-point Z-transform
 * z_k = W^k where W is arbitrary unit-circle step
 * ------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_fft_chirpz(int n, int m, double _Complex w,
                                      const double _Complex *input,
                                      double _Complex *output) {
    if (n <= 0 || m <= 0 || !input || !output) return FB_STATUS_INVALID_ARG;
    int L = next_pow2(n + m - 1);
    double _Complex *a = (double _Complex *)calloc((size_t)L, sizeof(double _Complex));
    double _Complex *b = (double _Complex *)calloc((size_t)L, sizeof(double _Complex));
    if (!a || !b) { free(a); free(b); return FB_STATUS_ALLOC_FAILED; }

    /* a[i] = x[i] * w^{i^2/2}  (chirp-modulated input) */
    for (int i = 0; i < n; i++) {
        double _Complex wi2 = cpow(w, (double _Complex)(0.5 * i * i));
        a[i] = input[i] * conj(wi2);
    }
    /* b[0..m-1] = w^{-j^2/2}, b[L-j] = b[j] */
    for (int j = 0; j < m; j++) {
        double _Complex wj2 = cpow(w, (double _Complex)(0.5 * j * j));
        b[j] = wj2;
    }
    for (int j = 1; j < n; j++) {
        double _Complex wj2 = cpow(w, (double _Complex)(0.5 * j * j));
        b[L - j] = wj2;
    }

    fb_fft_c2c_1d(L, a, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    fb_fft_c2c_1d(L, b, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    for (int i = 0; i < L; i++) a[i] *= b[i];
    fb_fft_c2c_1d(L, a, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);

    for (int k = 0; k < m; k++) {
        double _Complex wk2 = cpow(w, (double _Complex)(0.5 * k * k));
        output[k] = a[k] * conj(wk2);
    }
    free(a);
    free(b);
    return FB_STATUS_SUCCESS;
}

/* Single-precision chirp-z */
FBR_EXPORT fb_status_t fb_ffts_chirpz(int n, int m, float _Complex w,
                                       const float _Complex *input,
                                       float _Complex *output) {
    if (n <= 0 || m <= 0 || !input || !output) return FB_STATUS_INVALID_ARG;
    double _Complex *din = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    double _Complex *dout = (double _Complex *)malloc((size_t)m * sizeof(double _Complex));
    if (!din || !dout) { free(din); free(dout); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < n; i++) din[i] = (double)crealf(input[i]) + (double)cimagf(input[i]) * _Complex_I;
    double _Complex dw = (double)crealf(w) + (double)cimagf(w) * _Complex_I;
    fb_status_t st = fb_fft_chirpz(n, m, dw, din, dout);
    for (int k = 0; k < m; k++) output[k] = (float)creal(dout[k]) + (float)cimag(dout[k]) * _Complex_I;
    free(din); free(dout);
    return st;
}

/* -------------------------------------------------------------------
 * N-D plan constructors (arbitrary dimensionality, up to FB_FFT_MAX_ND_DIM)
 * Extends fb_fft_plan_t's sizes[] to support ndim up to FB_FFT_MAX_ND_DIM.
 * For reference impl, we execute as repeated 1D transforms along each axis.
 * ------------------------------------------------------------------- */
#define FB_FFT_MAX_ND_DIM 8

/* Internal: allocate a plan for arbitrary N-D transforms */
static fb_fft_plan_t *nd_plan_alloc(fb_fft_kind_t kind, fb_fft_direction_t dir,
                                     fb_fft_plan_mode_t mode, int ndim,
                                     const int *sizes) {
    if (ndim <= 0 || ndim > FB_FFT_MAX_ND_DIM || !sizes) return NULL;
    size_t total = 1;
    for (int d = 0; d < ndim; d++) {
        if (sizes[d] <= 0) return NULL;
        total *= (size_t)fb_fft_next_fast_size(sizes[d]);
    }
    fb_fft_plan_t *p = (fb_fft_plan_t *)calloc(1, sizeof(fb_fft_plan_t));
    if (!p) return NULL;
    p->kind = kind;
    p->dir  = dir;
    p->norm = FB_FFT_NORMALISE_NONE;
    p->ndim = ndim;
    /* Store up to 3 sizes in existing array; extended dims ignored at execute
     * (higher dims are handled by fb_fft_execute_nd which iterates axes) */
    for (int d = 0; d < ndim && d < 3; d++) p->sizes[d] = sizes[d];
    for (int d = 0; d < ndim && d < 3; d++) p->padded[d] = fb_fft_next_fast_size(sizes[d]);
    size_t elem_size = (kind == FFT_C2C_S || kind == FFT_R2C_S || kind == FFT_C2R_S)
                       ? sizeof(float _Complex) : sizeof(double _Complex);
    p->work_size = total * elem_size;
    p->work = malloc(p->work_size);
    if (!p->work) { free(p); return NULL; }
    return p;
}

FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2c_nd(int ndim, const int *sizes,
                                               double _Complex *in, double _Complex *out,
                                               fb_fft_direction_t dir,
                                               fb_fft_plan_mode_t mode) {
    fb_fft_plan_t *p = nd_plan_alloc(FFT_C2C_D, dir, mode, ndim, sizes);
    if (p) { p->in_ptr = in; p->out_ptr = out; }
    return p;
}

FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2c_nd(int ndim, const int *sizes,
                                                float _Complex *in, float _Complex *out,
                                                fb_fft_direction_t dir,
                                                fb_fft_plan_mode_t mode) {
    fb_fft_plan_t *p = nd_plan_alloc(FFT_C2C_S, dir, mode, ndim, sizes);
    if (p) { p->in_ptr = in; p->out_ptr = out; }
    return p;
}

FBR_EXPORT fb_fft_plan_t *fb_fft_plan_r2c_nd(int ndim, const int *sizes,
                                               double *in, double _Complex *out,
                                               fb_fft_plan_mode_t mode) {
    fb_fft_plan_t *p = nd_plan_alloc(FFT_R2C_D, FB_FFT_FORWARD, mode, ndim, sizes);
    if (p) { p->in_ptr = in; p->out_ptr = out; }
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_fft_plan_c2r_nd(int ndim, const int *sizes,
                                               double _Complex *in, double *out,
                                               fb_fft_plan_mode_t mode) {
    fb_fft_plan_t *p = nd_plan_alloc(FFT_C2R_D, FB_FFT_BACKWARD, mode, ndim, sizes);
    if (p) { p->in_ptr = in; p->out_ptr = out; }
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_r2c_nd(int ndim, const int *sizes,
                                                float *in, float _Complex *out,
                                                fb_fft_plan_mode_t mode) {
    fb_fft_plan_t *p = nd_plan_alloc(FFT_R2C_S, FB_FFT_FORWARD, mode, ndim, sizes);
    if (p) { p->in_ptr = in; p->out_ptr = out; }
    return p;
}
FBR_EXPORT fb_fft_plan_t *fb_ffts_plan_c2r_nd(int ndim, const int *sizes,
                                                float _Complex *in, float *out,
                                                fb_fft_plan_mode_t mode) {
    fb_fft_plan_t *p = nd_plan_alloc(FFT_C2R_S, FB_FFT_BACKWARD, mode, ndim, sizes);
    if (p) { p->in_ptr = in; p->out_ptr = out; }
    return p;
}

/* -------------------------------------------------------------------
 * FFT-based linear convolution: y = x * h  (output length = nx + nh - 1)
 * Uses zero-padding to next power-of-2
 * ------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_fft_convolve(int nx, const double *x,
                                        int nh, const double *h,
                                        double *y) {
    if (nx <= 0 || nh <= 0 || !x || !h || !y) return FB_STATUS_INVALID_ARG;
    int out_len = nx + nh - 1;
    int m = next_pow2(out_len);
    double _Complex *X = (double _Complex *)calloc((size_t)m, sizeof(double _Complex));
    double _Complex *H = (double _Complex *)calloc((size_t)m, sizeof(double _Complex));
    if (!X || !H) { free(X); free(H); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < nx; i++) X[i] = x[i];
    for (int i = 0; i < nh; i++) H[i] = h[i];
    fb_fft_c2c_1d(m, X, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    fb_fft_c2c_1d(m, H, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    for (int i = 0; i < m; i++) X[i] *= H[i];
    fb_fft_c2c_1d(m, X, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);
    for (int i = 0; i < out_len; i++) y[i] = creal(X[i]);
    free(X); free(H);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_ffts_convolve(int nx, const float *x,
                                         int nh, const float *h,
                                         float *y) {
    if (nx <= 0 || nh <= 0 || !x || !h || !y) return FB_STATUS_INVALID_ARG;
    int out_len = nx + nh - 1;
    double *dx = (double *)malloc((size_t)nx * sizeof(double));
    double *dh = (double *)malloc((size_t)nh * sizeof(double));
    double *dy = (double *)malloc((size_t)out_len * sizeof(double));
    if (!dx || !dh || !dy) { free(dx); free(dh); free(dy); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < nx; i++) dx[i] = x[i];
    for (int i = 0; i < nh; i++) dh[i] = h[i];
    fb_status_t st = fb_fft_convolve(nx, dx, nh, dh, dy);
    for (int i = 0; i < out_len; i++) y[i] = (float)dy[i];
    free(dx); free(dh); free(dy);
    return st;
}

/* -------------------------------------------------------------------
 * FFT-based autocorrelation: r[k] = sum_n x[n] * x[n+k]
 * ------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_fft_autocorrelation(int n, const double *x,
                                               double *result) {
    if (n <= 0 || !x || !result) return FB_STATUS_INVALID_ARG;
    int m = next_pow2(2 * n);
    double _Complex *X = (double _Complex *)calloc((size_t)m, sizeof(double _Complex));
    if (!X) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n; i++) X[i] = x[i];
    fb_fft_c2c_1d(m, X, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    for (int i = 0; i < m; i++) X[i] = X[i] * conj(X[i]);
    fb_fft_c2c_1d(m, X, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);
    for (int k = 0; k < n; k++) result[k] = creal(X[k]);
    free(X);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_ffts_autocorrelation(int n, const float *x,
                                                float *result) {
    if (n <= 0 || !x || !result) return FB_STATUS_INVALID_ARG;
    double *dx = (double *)malloc((size_t)n * sizeof(double));
    double *dr = (double *)malloc((size_t)n * sizeof(double));
    if (!dx || !dr) { free(dx); free(dr); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < n; i++) dx[i] = x[i];
    fb_status_t st = fb_fft_autocorrelation(n, dx, dr);
    for (int i = 0; i < n; i++) result[i] = (float)dr[i];
    free(dx); free(dr);
    return st;
}

/* -------------------------------------------------------------------
 * FFT-based cross-correlation: r[k] = sum_n x[n] * y[n+k]
 * ------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_fft_cross_correlation(int n,
                                                 const double *x,
                                                 const double *y,
                                                 double *result) {
    if (n <= 0 || !x || !y || !result) return FB_STATUS_INVALID_ARG;
    int m = next_pow2(2 * n);
    double _Complex *X = (double _Complex *)calloc((size_t)m, sizeof(double _Complex));
    double _Complex *Y = (double _Complex *)calloc((size_t)m, sizeof(double _Complex));
    if (!X || !Y) { free(X); free(Y); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < n; i++) { X[i] = x[i]; Y[i] = y[i]; }
    fb_fft_c2c_1d(m, X, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    fb_fft_c2c_1d(m, Y, FB_FFT_FORWARD, FB_FFT_NORMALISE_NONE);
    for (int i = 0; i < m; i++) X[i] = conj(X[i]) * Y[i];
    fb_fft_c2c_1d(m, X, FB_FFT_BACKWARD, FB_FFT_NORMALISE_FULL);
    for (int k = 0; k < n; k++) result[k] = creal(X[k]);
    free(X); free(Y);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_ffts_cross_correlation(int n,
                                                   const float *x,
                                                   const float *y,
                                                   float *result) {
    if (n <= 0 || !x || !y || !result) return FB_STATUS_INVALID_ARG;
    double *dx = (double *)malloc((size_t)n * sizeof(double));
    double *dy_a = (double *)malloc((size_t)n * sizeof(double));
    double *dr = (double *)malloc((size_t)n * sizeof(double));
    if (!dx || !dy_a || !dr) { free(dx); free(dy_a); free(dr); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < n; i++) { dx[i] = x[i]; dy_a[i] = y[i]; }
    fb_status_t st = fb_fft_cross_correlation(n, dx, dy_a, dr);
    for (int i = 0; i < n; i++) result[i] = (float)dr[i];
    free(dx); free(dy_a); free(dr);
    return st;
}
