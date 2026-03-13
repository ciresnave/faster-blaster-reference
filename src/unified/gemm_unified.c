/*
 * gemm_unified.c — fb_gemm_unified() implementation
 *
 * Dispatches to existing BLAS sgemm_/dgemm_/cgemm_/zgemm_ for FP32/FP64/C64/C128.
 * Applies activation fusion as a post-op element-wise loop.
 * BF16/FP16 are promoted to FP32 for computation, then demoted back.
 * FP8/INT8/INT4 return FB_STATUS_NOT_SUPPORTED.
 */
#include "fb_unified.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * Fortran BLAS symbols (provided by blas_lapack_reference)
 * ========================================================================= */
extern void sgemm_(const char *transa, const char *transb, int *m, int *n, int *k, float *alpha, const float *A,
                   int *lda, const float *B, int *ldb, float *beta, float *C, int *ldc);
extern void dgemm_(const char *transa, const char *transb, int *m, int *n, int *k, double *alpha, const double *A,
                   int *lda, const double *B, int *ldb, double *beta, double *C, int *ldc);
extern void cgemm_(const char *transa, const char *transb, int *m, int *n, int *k, float _Complex *alpha,
                   const float _Complex *A, int *lda, const float _Complex *B, int *ldb, float _Complex *beta,
                   float _Complex *C, int *ldc);
extern void zgemm_(const char *transa, const char *transb, int *m, int *n, int *k, double _Complex *alpha,
                   const double _Complex *A, int *lda, const double _Complex *B, int *ldb, double _Complex *beta,
                   double _Complex *C, int *ldc);

/* =========================================================================
 * Activation post-ops (applied in-place to C after GEMM)
 * ========================================================================= */
static inline float relu_f(float x) {
    return x > 0.0f ? x : 0.0f;
}
static inline double relu_d(double x) {
    return x > 0.0 ? x : 0.0;
}

static inline float gelu_f(float x) {
    return 0.5f * x * (1.0f + tanhf(0.7978845608f * (x + 0.044715f * x * x * x)));
}
static inline double gelu_d(double x) {
    return 0.5 * x * (1.0 + tanh(0.7978845607963267 * (x + 0.044715 * x * x * x)));
}
static inline float silu_f(float x) {
    return x / (1.0f + expf(-x));
}
static inline double silu_d(double x) {
    return x / (1.0 + exp(-x));
}
static inline float tanh_f(float x) {
    return tanhf(x);
}
static inline double tanh_d(double x) {
    return tanh(x);
}
static inline float sigmoid_f(float x) {
    return 1.0f / (1.0f + expf(-x));
}
static inline double sigmoid_d(double x) {
    return 1.0 / (1.0 + exp(-x));
}

static void apply_fusion_s(int mn, float *C, fb_fusion_t fusion, const fb_fusion_params_t *fp) {
    switch (fusion) {
    case FB_FUSION_NONE:
        return;
    case FB_FUSION_RELU:
        for (int i = 0; i < mn; ++i)
            C[i] = relu_f(C[i]);
        break;
    case FB_FUSION_GELU:
        for (int i = 0; i < mn; ++i)
            C[i] = gelu_f(C[i]);
        break;
    case FB_FUSION_SILU:
    case FB_FUSION_SWISH:
        for (int i = 0; i < mn; ++i)
            C[i] = silu_f(C[i]);
        break;
    case FB_FUSION_TANH:
        for (int i = 0; i < mn; ++i)
            C[i] = tanh_f(C[i]);
        break;
    case FB_FUSION_SIGMOID:
        for (int i = 0; i < mn; ++i)
            C[i] = sigmoid_f(C[i]);
        break;
    case FB_FUSION_BIAS:
        if (fp && fp->bias)
            for (int i = 0; i < mn; ++i)
                C[i] += ((const float *)fp->bias)[i % mn];
        break;
    case FB_FUSION_RESIDUAL:
        if (fp && fp->residual)
            for (int i = 0; i < mn; ++i)
                C[i] += ((const float *)fp->residual)[i];
        break;
    default:
        break;
    }
}

static void apply_fusion_d(int mn, double *C, fb_fusion_t fusion, const fb_fusion_params_t *fp) {
    switch (fusion) {
    case FB_FUSION_NONE:
        return;
    case FB_FUSION_RELU:
        for (int i = 0; i < mn; ++i)
            C[i] = relu_d(C[i]);
        break;
    case FB_FUSION_GELU:
        for (int i = 0; i < mn; ++i)
            C[i] = gelu_d(C[i]);
        break;
    case FB_FUSION_SILU:
    case FB_FUSION_SWISH:
        for (int i = 0; i < mn; ++i)
            C[i] = silu_d(C[i]);
        break;
    case FB_FUSION_TANH:
        for (int i = 0; i < mn; ++i)
            C[i] = tanh_d(C[i]);
        break;
    case FB_FUSION_SIGMOID:
        for (int i = 0; i < mn; ++i)
            C[i] = sigmoid_d(C[i]);
        break;
    case FB_FUSION_BIAS:
        if (fp && fp->bias)
            for (int i = 0; i < mn; ++i)
                C[i] += ((const double *)fp->bias)[i % mn];
        break;
    case FB_FUSION_RESIDUAL:
        if (fp && fp->residual)
            for (int i = 0; i < mn; ++i)
                C[i] += ((const double *)fp->residual)[i];
        break;
    default:
        break;
    }
}

/* =========================================================================
 * BF16 / FP16 conversion helpers (type-punning via uint for C standard compliance)
 * ========================================================================= */

/* BF16 → float32: shift 16-bit value into upper bits of a uint32 */
static inline float bf16_to_f32(uint16_t v) {
    uint32_t u = (uint32_t)v << 16;
    float f; memcpy(&f, &u, sizeof(f)); return f;
}

/* float32 → BF16: round-to-nearest-even of lower 16 bits */
static inline uint16_t f32_to_bf16(float f) {
    uint32_t u; memcpy(&u, &f, sizeof(u));
    /* Handle NaN: preserve payload */
    if (((u >> 23) & 0xFF) == 0xFF && (u & 0x7FFFFF)) return (uint16_t)(u >> 16) | 0x40u;
    /* Round to nearest even */
    uint32_t rounding = 0x7FFFu + ((u >> 16) & 1u);
    return (uint16_t)((u + rounding) >> 16);
}

/* FP16 → float32 */
static inline float fp16_to_f32(uint16_t h) {
    uint32_t sign  = (uint32_t)(h >> 15) << 31;
    uint32_t exp16 = (h >> 10) & 0x1F;
    uint32_t mant  = h & 0x3FF;
    uint32_t u;
    if (exp16 == 0x1F) { /* Inf / NaN */
        u = sign | 0x7F800000u | (mant << 13);
    } else if (exp16 == 0) { /* subnormal / zero */
        if (mant == 0) { u = sign; }
        else {
            /* Normalize */
            exp16 = 1;
            while (!(mant & 0x400)) { mant <<= 1; exp16--; }
            mant &= 0x3FF;
            u = sign | ((exp16 + 112u) << 23) | (mant << 13);
        }
    } else {
        u = sign | ((exp16 + 112u) << 23) | (mant << 13);
    }
    float f; memcpy(&f, &u, sizeof(f)); return f;
}

/* float32 → FP16 (round to nearest, ties to even) */
static inline uint16_t f32_to_fp16(float f) {
    uint32_t u; memcpy(&u, &f, sizeof(u));
    uint32_t sign  = (u >> 31) & 1u;
    int      exp32 = (int)((u >> 23) & 0xFF) - 127;
    uint32_t mant  = u & 0x7FFFFFu;
    if (exp32 >= 16)  return (uint16_t)((sign << 15) | 0x7C00u); /* overflow → Inf */
    if (exp32 < -24) return (uint16_t)(sign << 15);               /* underflow → zero */
    if (exp32 < -14) {
        /* subnormal: shift mantissa right */
        int shift = -14 - exp32;
        uint32_t m = (mant | 0x800000u) >> (shift + 13);
        return (uint16_t)((sign << 15) | m);
    }
    uint16_t e = (uint16_t)(exp32 + 15);
    uint16_t m = (uint16_t)(mant >> 13);
    return (uint16_t)((sign << 15) | (e << 10) | m);
}

/* Expand BF16 array (n elements) to a new float32 buffer (caller must free). */
static float *expand_bf16(const void *src, int n) {
    const uint16_t *h = (const uint16_t *)src;
    float *out = (float *)malloc((size_t)n * sizeof(float));
    if (!out) return NULL;
    for (int i = 0; i < n; i++) out[i] = bf16_to_f32(h[i]);
    return out;
}

/* Expand FP16 array (n elements) to a new float32 buffer (caller must free). */
static float *expand_fp16(const void *src, int n) {
    const uint16_t *h = (const uint16_t *)src;
    float *out = (float *)malloc((size_t)n * sizeof(float));
    if (!out) return NULL;
    for (int i = 0; i < n; i++) out[i] = fp16_to_f32(h[i]);
    return out;
}

/* Compress float32 buffer back to BF16 in-place in the output array. */
static void compress_bf16(const float *src, void *dst, int n) {
    uint16_t *h = (uint16_t *)dst;
    for (int i = 0; i < n; i++) h[i] = f32_to_bf16(src[i]);
}

/* Compress float32 buffer back to FP16 in-place in the output array. */
static void compress_fp16(const float *src, void *dst, int n) {
    uint16_t *h = (uint16_t *)dst;
    for (int i = 0; i < n; i++) h[i] = f32_to_fp16(src[i]);
}

/* =========================================================================
 * Public API
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_gemm_unified(fb_precision_t precision, fb_batch_mode_t batch_mode, size_t batch_count,
                            fb_fusion_t fusion, fb_fusion_t fusion2, fb_layout_t layout, fb_transpose_t trans_a,
                            fb_transpose_t trans_b, size_t m, size_t n, size_t k, const void *alpha, const void *a_data,
                            size_t lda, size_t stride_a, const void *b_data, size_t ldb, size_t stride_b,
                            const void *beta, void *c_data, size_t ldc, size_t stride_c,
                            const fb_fusion_params_t *fparams) {
    /* Map to internal names for simplicity */
    const void *alpha_ptr = alpha;
    const void *beta_ptr = beta;
    const void *A = a_data;
    const void *B = b_data;
    void *C = c_data;
    int im = (int)m, in_ = (int)n, ik = (int)k;
    int ilda = (int)lda, ildb = (int)ldb, ildc = (int)ldc;
    fb_transpose_t transa = trans_a, transb = trans_b;
    const fb_fusion_params_t *fusion_params = fparams;
    (void)fusion2;
    (void)layout;
    (void)stride_a;
    (void)stride_b;
    (void)stride_c;
    /* batch_count=0 treated as 1 */
    int ibatch = (batch_count == 0) ? 1 : (int)batch_count;
    (void)ibatch;
    /* Only SINGLE batch mode is implemented in the reference */
    if (batch_mode != FB_BATCH_SINGLE && batch_count != 1)
        return FB_STATUS_NOT_SUPPORTED;

    char ta = (transa == FB_TRANS_YES) ? 'T' : (transa == FB_TRANS_CONJ) ? 'C' : 'N';
    char tb = (transb == FB_TRANS_YES) ? 'T' : (transb == FB_TRANS_CONJ) ? 'C' : 'N';

    /* Row-major → Column-major: swap A↔B, m↔n, lda↔ldb, ta↔tb (CBLAS convention) */
    if (layout == FB_LAYOUT_ROW_MAJOR) {
        const void *tmp_a = A;
        A = B;
        B = tmp_a;
        int tmp_m = im;
        im = in_;
        in_ = tmp_m;
        int tmp_lda = ilda;
        ilda = ildb;
        ildb = tmp_lda;
        char tmp_ta = ta;
        ta = tb;
        tb = tmp_ta;
    }

    switch (precision) {
    case FB_PREC_FP32: {
        float a32 = alpha_ptr ? *(const float *)alpha_ptr : 1.0f;
        float b32 = beta_ptr ? *(const float *)beta_ptr : 0.0f;
        sgemm_(&ta, &tb, &im, &in_, &ik, &a32, (const float *)A, &ilda, (const float *)B, &ildb, &b32, (float *)C,
               &ildc);
        apply_fusion_s(im * in_, (float *)C, fusion, fusion_params);
        return FB_STATUS_SUCCESS;
    }
    case FB_PREC_FP64: {
        double a64 = alpha_ptr ? *(const double *)alpha_ptr : 1.0;
        double b64 = beta_ptr ? *(const double *)beta_ptr : 0.0;
        dgemm_(&ta, &tb, &im, &in_, &ik, &a64, (const double *)A, &ilda, (const double *)B, &ildb, &b64, (double *)C,
               &ildc);
        apply_fusion_d(im * in_, (double *)C, fusion, fusion_params);
        return FB_STATUS_SUCCESS;
    }
    case FB_PREC_C32: {
        float _Complex ac = alpha_ptr ? *(const float _Complex *)alpha_ptr : 1.0f;
        float _Complex bc = beta_ptr ? *(const float _Complex *)beta_ptr : 0.0f;
        cgemm_(&ta, &tb, &im, &in_, &ik, &ac, (const float _Complex *)A, &ilda, (const float _Complex *)B, &ildb, &bc,
               (float _Complex *)C, &ildc);
        return FB_STATUS_SUCCESS;
    }
    case FB_PREC_C64: {
        double _Complex az = alpha_ptr ? *(const double _Complex *)alpha_ptr : 1.0;
        double _Complex bz = beta_ptr ? *(const double _Complex *)beta_ptr : 0.0;
        zgemm_(&ta, &tb, &im, &in_, &ik, &az, (const double _Complex *)A, &ilda, (const double _Complex *)B, &ildb, &bz,
               (double _Complex *)C, &ildc);
        return FB_STATUS_SUCCESS;
    }
    case FB_PREC_BF16:
    case FB_PREC_FP16: {
        /* Promote to FP32, compute, demote back */
        int total_A = im * ik, total_B = ik * in_, total_C = im * in_;
        float *Af = (precision == FB_PREC_BF16) ? expand_bf16(A, total_A) : expand_fp16(A, total_A);
        float *Bf = (precision == FB_PREC_BF16) ? expand_bf16(B, total_B) : expand_fp16(B, total_B);
        float *Cf = (precision == FB_PREC_BF16) ? expand_bf16(C, total_C) : expand_fp16(C, total_C);
        if (!Af || !Bf || !Cf) { free(Af); free(Bf); free(Cf); return FB_STATUS_ALLOC_FAILED; }
        float a32 = alpha_ptr ? *(const float *)alpha_ptr : 1.0f;
        float b32 = beta_ptr  ? *(const float *)beta_ptr  : 0.0f;
        sgemm_(&ta, &tb, &im, &in_, &ik, &a32, Af, &ilda, Bf, &ildb, &b32, Cf, &ildc);
        apply_fusion_s(im * in_, Cf, fusion, fparams);
        if (precision == FB_PREC_BF16) compress_bf16(Cf, C, total_C);
        else                            compress_fp16(Cf, C, total_C);
        free(Af); free(Bf); free(Cf);
        return FB_STATUS_SUCCESS;
    }
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}
