/**
 * fb_lpgemm.c — Low-Precision GEMM Reference Implementation (Section 16)
 *
 * Thin wrappers calling an internal SGEMM reference after precision conversion.
 * All BF16 inputs/outputs are passed as void* and cast to uint16_t* internally.
 * For the reference library these are exact-semantic implementations.
 */

#include "../include/fb_lpgemm.h"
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
 * BF16 ↔ FP32 helpers
 * ========================================================================= */
static float bf16_to_f32(uint16_t v) {
    uint32_t u = (uint32_t)v << 16;
    float f;
    memcpy(&f, &u, sizeof(f));
    return f;
}

static uint16_t f32_to_bf16(float v) {
    uint32_t u;
    memcpy(&u, &v, sizeof(u));
    return (uint16_t)(u >> 16);
}

/* =========================================================================
 * Internal FP32 GEMM: C = alpha * A * B + beta * C  (row-major)
 * Uses double accumulation for reference precision.
 * ========================================================================= */
static void sgemm_ref(int M, int N, int K, float alpha,
                       const float *A, const float *B,
                       float beta, float *C) {
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            double acc = 0.0, kc = 0.0;
            for (int k = 0; k < K; k++) { KAHAN_STEP(acc, kc, (double)A[i*K+k] * B[k*N+j]); }
            C[i*N+j] = (float)(beta * C[i*N+j] + alpha * acc);
        }
    }
}

/* =========================================================================
 * Shared helpers for fused operations
 * ========================================================================= */
static void add_bias_f32(float *C, const float *bias, int M, int N) {
    for (int i = 0; i < M; i++)
        for (int j = 0; j < N; j++) C[i*N+j] += bias[j];
}

/* act: 0=none, 1=relu, 2=gelu, 3=sigmoid, 4=tanh */
static void apply_act(float *C, int n, int act) {
    for (int i = 0; i < n; i++) {
        float x = C[i];
        switch (act) {
            case 1: C[i] = x > 0.0f ? x : 0.0f; break;
            case 2: C[i] = 0.5f * x * (1.0f + erff(x * 0.70710678f)); break;
            case 3: C[i] = 1.0f / (1.0f + expf(-x)); break;
            case 4: C[i] = tanhf(x); break;
            default: break;
        }
    }
}

/* =========================================================================
 * 16.1 Single GEMM variants
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_lpgemm_fp32(int M, int N, int K,
                            float alpha, const float *A, const float *B,
                            float beta, float *C) {
    if (!A || !B || !C || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    sgemm_ref(M, N, K, alpha, A, B, beta, C);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_lpgemm_bf16(int M, int N, int K,
                            float alpha, const void *A, const void *B,
                            float beta, float *C) {
    if (!A || !B || !C || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    const uint16_t *Ab = (const uint16_t *)A;
    const uint16_t *Bb = (const uint16_t *)B;
    float *Af = (float *)malloc((size_t)(M*K) * sizeof(float));
    float *Bf = (float *)malloc((size_t)(K*N) * sizeof(float));
    if (!Af || !Bf) { free(Af); free(Bf); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < M*K; i++) Af[i] = bf16_to_f32(Ab[i]);
    for (int i = 0; i < K*N; i++) Bf[i] = bf16_to_f32(Bb[i]);
    sgemm_ref(M, N, K, alpha, Af, Bf, beta, C);
    free(Af); free(Bf);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_lpgemm_bf16_bf16(int M, int N, int K,
                                 float alpha, const void *A, const void *B,
                                 float beta, void *C) {
    if (!A || !B || !C || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    uint16_t *Cb = (uint16_t *)C;
    float *Cf = (float *)calloc((size_t)(M*N), sizeof(float));
    if (!Cf) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < M*N; i++) Cf[i] = bf16_to_f32(Cb[i]);
    fb_status_t s = fb_lpgemm_bf16(M, N, K, alpha, A, B, beta, Cf);
    if (s == FB_STATUS_SUCCESS)
        for (int i = 0; i < M*N; i++) Cb[i] = f32_to_bf16(Cf[i]);
    free(Cf);
    return s;
}

FBR_EXPORT fb_status_t fb_lpgemm_int8(int M, int N, int K,
                            float alpha, const int8_t *A, const int8_t *B,
                            float beta, int32_t *C) {
    if (!A || !B || !C || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            int32_t acc = 0;
            for (int k = 0; k < K; k++) acc += (int32_t)A[i*K+k] * B[k*N+j];
            C[i*N+j] = (int32_t)((float)C[i*N+j] * beta + alpha * (float)acc);
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_lpgemm_int8_fp32(int M, int N, int K,
                                 float alpha, const int8_t *A, const int8_t *B,
                                 float beta, float *C, float scale) {
    if (!A || !B || !C || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            double acc = 0.0, kc = 0.0;
            for (int k = 0; k < K; k++) { KAHAN_STEP(acc, kc, (double)A[i*K+k] * B[k*N+j]); }
            C[i*N+j] = scale * (float)(beta * (double)C[i*N+j] + alpha * acc);
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 16.1b Batch GEMM (array-of-pointers, batch is first parameter)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_batch_gemm_fp32(int batch, int M, int N, int K,
                                float alpha, const float **A, const float **B,
                                float beta, float **C) {
    if (!A || !B || !C || batch <= 0) return FB_STATUS_INVALID_ARG;
    for (int b = 0; b < batch; b++)
        sgemm_ref(M, N, K, alpha, A[b], B[b], beta, C[b]);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_batch_gemm_bf16(int batch, int M, int N, int K,
                                float alpha, const void **A, const void **B,
                                float beta, void **C) {
    if (!A || !B || !C || batch <= 0) return FB_STATUS_INVALID_ARG;
    for (int b = 0; b < batch; b++) {
        /* Output C[b] treated as float* (mixed-precision output) */
        fb_status_t s = fb_lpgemm_bf16(M, N, K, alpha, A[b], B[b], beta, (float *)C[b]);
        if (s != FB_STATUS_SUCCESS) return s;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_batch_gemm_int8(int batch, int M, int N, int K,
                                float alpha, const int8_t **A, const int8_t **B,
                                float beta, int32_t **C) {
    if (!A || !B || !C || batch <= 0) return FB_STATUS_INVALID_ARG;
    for (int b = 0; b < batch; b++) {
        fb_status_t s = fb_lpgemm_int8(M, N, K, alpha, A[b], B[b], beta, C[b]);
        if (s != FB_STATUS_SUCCESS) return s;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 16.1c Batched strided GEMM (batch first)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_batch_gemm_strided_fp32(int batch, int M, int N, int K,
                                        float alpha, const float *A, int strideA,
                                        const float *B, int strideB,
                                        float beta, float *C, int strideC) {
    if (!A || !B || !C || batch <= 0) return FB_STATUS_INVALID_ARG;
    for (int b = 0; b < batch; b++)
        sgemm_ref(M, N, K, alpha, A + b*strideA, B + b*strideB, beta, C + b*strideC);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_batch_gemm_strided_bf16(int batch, int M, int N, int K,
                                        float alpha, const void *A, int strideA,
                                        const void *B, int strideB,
                                        float beta, void *C, int strideC) {
    if (!A || !B || !C || batch <= 0) return FB_STATUS_INVALID_ARG;
    const uint16_t *Ab = (const uint16_t *)A;
    const uint16_t *Bb = (const uint16_t *)B;
    float *Cf = (float *)C;
    for (int b = 0; b < batch; b++) {
        fb_status_t s = fb_lpgemm_bf16(M, N, K, alpha,
                                        Ab + b*strideA, Bb + b*strideB,
                                        beta, Cf + b*strideC);
        if (s != FB_STATUS_SUCCESS) return s;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_batch_gemm_strided_int8(int batch, int M, int N, int K,
                                        float alpha, const int8_t *A, int strideA,
                                        const int8_t *B, int strideB,
                                        float beta, int32_t *C, int strideC) {
    if (!A || !B || !C || batch <= 0) return FB_STATUS_INVALID_ARG;
    for (int b = 0; b < batch; b++) {
        fb_status_t s = fb_lpgemm_int8(M, N, K, alpha,
                                        A + b*strideA, B + b*strideB,
                                        beta, C + b*strideC);
        if (s != FB_STATUS_SUCCESS) return s;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 16.4 Asymmetric quantized GEMM
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_qgemm_int8_asymmetric(int M, int N, int K,
                                      const int8_t *A, const int8_t *B,
                                      int32_t *C,
                                      float scale_A, float scale_B,
                                      int32_t zero_point_A,
                                      int32_t zero_point_B) {
    if (!A || !B || !C || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    float scale = scale_A * scale_B;
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            int32_t acc = 0;
            for (int k = 0; k < K; k++)
                acc += (int32_t)(A[i*K+k] - (int8_t)zero_point_A) *
                       (int32_t)(B[k*N+j] - (int8_t)zero_point_B);
            C[i*N+j] = (int32_t)(scale * (float)acc);
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 16.5 GEMM with bias
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_gemm_bias_fp32(int M, int N, int K,
                               float alpha, const float *A, const float *B,
                               float beta, float *C, const float *bias) {
    if (!A || !B || !C || !bias || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    sgemm_ref(M, N, K, alpha, A, B, beta, C);
    add_bias_f32(C, bias, M, N);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_gemm_bias_bf16(int M, int N, int K,
                               float alpha, const void *A, const void *B,
                               float beta, void *C, const void *bias) {
    if (!A || !B || !C || !bias || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    float *Cf = (float *)C;
    /* bias treated as BF16 */
    const uint16_t *bias_b = (const uint16_t *)bias;
    fb_status_t s = fb_lpgemm_bf16(M, N, K, alpha, A, B, beta, Cf);
    if (s == FB_STATUS_SUCCESS) {
        /* expand BF16 bias and add */
        for (int i = 0; i < M; i++)
            for (int j = 0; j < N; j++)
                Cf[i*N+j] += bf16_to_f32(bias_b[j]);
    }
    return s;
}

FBR_EXPORT fb_status_t fb_gemm_bias_int8(int M, int N, int K,
                               float alpha, const int8_t *A, const int8_t *B,
                               float beta, int32_t *C, const int32_t *bias) {
    if (!A || !B || !C || !bias || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    fb_status_t s = fb_lpgemm_int8(M, N, K, alpha, A, B, beta, C);
    if (s == FB_STATUS_SUCCESS)
        for (int i = 0; i < M; i++)
            for (int j = 0; j < N; j++)
                C[i*N+j] += bias[j];
    return s;
}

/* =========================================================================
 * 16.6 Fused bias + activation — FP32
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_gemm_bias_relu_fp32(int M, int N, int K,
                                    float alpha, const float *A, const float *B,
                                    float beta, float *C, const float *bias) {
    fb_status_t s = fb_gemm_bias_fp32(M, N, K, alpha, A, B, beta, C, bias);
    if (s == FB_STATUS_SUCCESS) apply_act(C, M*N, 1);
    return s;
}

FBR_EXPORT fb_status_t fb_gemm_bias_gelu_fp32(int M, int N, int K,
                                    float alpha, const float *A, const float *B,
                                    float beta, float *C, const float *bias) {
    fb_status_t s = fb_gemm_bias_fp32(M, N, K, alpha, A, B, beta, C, bias);
    if (s == FB_STATUS_SUCCESS) apply_act(C, M*N, 2);
    return s;
}

FBR_EXPORT fb_status_t fb_gemm_bias_sigmoid_fp32(int M, int N, int K,
                                       float alpha, const float *A, const float *B,
                                       float beta, float *C, const float *bias) {
    fb_status_t s = fb_gemm_bias_fp32(M, N, K, alpha, A, B, beta, C, bias);
    if (s == FB_STATUS_SUCCESS) apply_act(C, M*N, 3);
    return s;
}

FBR_EXPORT fb_status_t fb_gemm_bias_tanh_fp32(int M, int N, int K,
                                    float alpha, const float *A, const float *B,
                                    float beta, float *C, const float *bias) {
    fb_status_t s = fb_gemm_bias_fp32(M, N, K, alpha, A, B, beta, C, bias);
    if (s == FB_STATUS_SUCCESS) apply_act(C, M*N, 4);
    return s;
}

/* =========================================================================
 * 16.7 Fused bias + activation — BF16
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_gemm_bias_relu_bf16(int M, int N, int K,
                                    float alpha, const void *A, const void *B,
                                    float beta, void *C, const void *bias) {
    fb_status_t s = fb_gemm_bias_bf16(M, N, K, alpha, A, B, beta, C, bias);
    if (s == FB_STATUS_SUCCESS) apply_act((float *)C, M*N, 1);
    return s;
}

FBR_EXPORT fb_status_t fb_gemm_bias_gelu_bf16(int M, int N, int K,
                                    float alpha, const void *A, const void *B,
                                    float beta, void *C, const void *bias) {
    fb_status_t s = fb_gemm_bias_bf16(M, N, K, alpha, A, B, beta, C, bias);
    if (s == FB_STATUS_SUCCESS) apply_act((float *)C, M*N, 2);
    return s;
}

FBR_EXPORT fb_status_t fb_gemm_bias_sigmoid_bf16(int M, int N, int K,
                                       float alpha, const void *A, const void *B,
                                       float beta, void *C, const void *bias) {
    fb_status_t s = fb_gemm_bias_bf16(M, N, K, alpha, A, B, beta, C, bias);
    if (s == FB_STATUS_SUCCESS) apply_act((float *)C, M*N, 3);
    return s;
}

FBR_EXPORT fb_status_t fb_gemm_bias_tanh_bf16(int M, int N, int K,
                                    float alpha, const void *A, const void *B,
                                    float beta, void *C, const void *bias) {
    fb_status_t s = fb_gemm_bias_bf16(M, N, K, alpha, A, B, beta, C, bias);
    if (s == FB_STATUS_SUCCESS) apply_act((float *)C, M*N, 4);
    return s;
}

/* =========================================================================
 * 16.8 Quantized fused bias + activation
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_qgemm_bias_relu_int8(int M, int N, int K,
                                     const int8_t *A, const int8_t *B,
                                     const int32_t *bias, int32_t *C,
                                     float scale) {
    if (!A || !B || !C || !bias || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    /* Compute int8 GEMM with scale */
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            int32_t acc = 0;
            for (int k = 0; k < K; k++) acc += (int32_t)A[i*K+k] * B[k*N+j];
            float v = scale * (float)(acc + bias[j]);
            /* ReLU then requantize to int32 */
            C[i*N+j] = (v > 0.0f) ? (int32_t)v : 0;
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_qgemm_bias_gelu_int8(int M, int N, int K,
                                     const int8_t *A, const int8_t *B,
                                     const int32_t *bias, int32_t *C,
                                     float scale) {
    if (!A || !B || !C || !bias || M <= 0 || N <= 0 || K <= 0) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            int32_t acc = 0;
            for (int k = 0; k < K; k++) acc += (int32_t)A[i*K+k] * B[k*N+j];
            float x = scale * (float)(acc + bias[j]);
            float gelu = 0.5f * x * (1.0f + erff(x * 0.70710678f));
            C[i*N+j] = (int32_t)gelu;
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 16.9 Fused GEMM + bias + residual + ReLU
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_gemm_bias_residual_relu_fp32(int M, int N, int K,
                                             float alpha, const float *A,
                                             const float *B, float beta,
                                             float *C, const float *bias,
                                             const float *residual) {
    if (!A || !B || !C || !bias || !residual || M <= 0 || N <= 0 || K <= 0)
        return FB_STATUS_INVALID_ARG;
    sgemm_ref(M, N, K, alpha, A, B, beta, C);
    for (int i = 0; i < M*N; i++) {
        C[i] += bias[i % N] + residual[i];
        C[i] = C[i] > 0.0f ? C[i] : 0.0f;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_gemm_bias_residual_relu_bf16(int M, int N, int K,
                                             float alpha, const void *A,
                                             const void *B, float beta,
                                             void *C, const void *bias,
                                             const void *residual) {
    if (!A || !B || !C || !bias || !residual || M <= 0 || N <= 0 || K <= 0)
        return FB_STATUS_INVALID_ARG;
    float *Cf = (float *)C;
    const uint16_t *bias_b = (const uint16_t *)bias;
    const uint16_t *res_b  = (const uint16_t *)residual;
    fb_status_t s = fb_lpgemm_bf16(M, N, K, alpha, A, B, beta, Cf);
    if (s != FB_STATUS_SUCCESS) return s;
    for (int i = 0; i < M*N; i++) {
        Cf[i] += bf16_to_f32(bias_b[i % N]) + bf16_to_f32(res_b[i]);
        Cf[i] = Cf[i] > 0.0f ? Cf[i] : 0.0f;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 16.10 Fused GEMM + bias + LayerNorm
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_gemm_bias_layernorm_fp32(int M, int N, int K,
                                         float alpha, const float *A,
                                         const float *B, float beta,
                                         float *C, const float *bias,
                                         const float *gamma, const float *beta_ln,
                                         float eps) {
    if (!A || !B || !C || !bias || M <= 0 || N <= 0 || K <= 0)
        return FB_STATUS_INVALID_ARG;
    sgemm_ref(M, N, K, alpha, A, B, beta, C);
    add_bias_f32(C, bias, M, N);
    /* LayerNorm across N dimension per row */
    for (int i = 0; i < M; i++) {
        float *row = C + i * N;
        double mean = 0.0, kc_mean = 0.0;
        for (int j = 0; j < N; j++) { KAHAN_STEP(mean, kc_mean, row[j]); }
        mean /= N;
        double var = 0.0, kc_var = 0.0;
        for (int j = 0; j < N; j++) { double d = row[j] - mean; KAHAN_STEP(var, kc_var, d*d); }
        var /= N;
        double inv = 1.0 / sqrt(var + eps);
        for (int j = 0; j < N; j++) {
            float g = gamma   ? gamma[j]   : 1.0f;
            float b = beta_ln ? beta_ln[j] : 0.0f;
            row[j] = g * (float)((row[j] - mean) * inv) + b;
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_gemm_bias_layernorm_bf16(int M, int N, int K,
                                         float alpha, const void *A,
                                         const void *B, float beta,
                                         void *C, const void *bias,
                                         const float *gamma, const float *beta_ln,
                                         float eps) {
    if (!A || !B || !C || !bias || M <= 0 || N <= 0 || K <= 0)
        return FB_STATUS_INVALID_ARG;
    float *Cf = (float *)C;
    const uint16_t *bias_b = (const uint16_t *)bias;
    fb_status_t s = fb_lpgemm_bf16(M, N, K, alpha, A, B, beta, Cf);
    if (s != FB_STATUS_SUCCESS) return s;
    /* Expand BF16 bias to float and add */
    for (int i = 0; i < M; i++)
        for (int j = 0; j < N; j++)
            Cf[i*N+j] += bf16_to_f32(bias_b[j]);
    /* Apply LayerNorm per row */
    for (int i = 0; i < M; i++) {
        float *row = Cf + i * N;
        double mean = 0.0, kc_mean = 0.0;
        for (int j = 0; j < N; j++) { KAHAN_STEP(mean, kc_mean, row[j]); }
        mean /= N;
        double var = 0.0, kc_var = 0.0;
        for (int j = 0; j < N; j++) { double d = row[j] - mean; KAHAN_STEP(var, kc_var, d*d); }
        var /= N;
        double inv = 1.0 / sqrt(var + eps);
        for (int j = 0; j < N; j++) {
            float g = gamma   ? gamma[j]   : 1.0f;
            float b = beta_ln ? beta_ln[j] : 0.0f;
            row[j] = g * (float)((row[j] - mean) * inv) + b;
        }
    }
    return FB_STATUS_SUCCESS;
}
