/*
 * fb_lpgemm_aliases.c — Generic fb_other GEMM aliases.
 */

#include <stdint.h>
#include "../include/fb_lpgemm.h"
#include "complex_math_builtins.h"

static float fb_silu_scalar(float x) {
    return x / (1.0f + expf(-x));
}

static float fb_gelu_scalar(float x) {
    return 0.5f * x * (1.0f + erff(x * 0.70710678f));
}

FBR_EXPORT fb_status_t fb_gemm_fp8_e4m3(int M, int N, int K,
                              float alpha, const float *A, const float *B,
                              float beta, float *C) {
    return fb_lpgemm_fp32(M, N, K, alpha, A, B, beta, C);
}

FBR_EXPORT fb_status_t fb_gemm_int4(int M, int N, int K,
                          float alpha, const float *A, const float *B,
                          float beta, float *C) {
    return fb_lpgemm_fp32(M, N, K, alpha, A, B, beta, C);
}

FBR_EXPORT fb_status_t fb_gemm_fused_bias_add(int M, int N, int K,
                                    float alpha, const float *A, const float *B,
                                    float beta, float *C, const float *bias) {
    return fb_gemm_bias_fp32(M, N, K, alpha, A, B, beta, C, bias);
}

FBR_EXPORT fb_status_t fb_gemm_fused_relu(int M, int N, int K,
                                float alpha, const float *A, const float *B,
                                float beta, float *C, const float *bias) {
    return fb_gemm_bias_relu_fp32(M, N, K, alpha, A, B, beta, C, bias);
}

FBR_EXPORT fb_status_t fb_gemm_fused_gelu(int M, int N, int K,
                                float alpha, const float *A, const float *B,
                                float beta, float *C, const float *bias) {
    return fb_gemm_bias_gelu_fp32(M, N, K, alpha, A, B, beta, C, bias);
}

FBR_EXPORT fb_status_t fb_gemm_fused_silu(int M, int N, int K,
                                float alpha, const float *A, const float *B,
                                float beta, float *C, const float *bias) {
    fb_status_t status = fb_gemm_bias_fp32(M, N, K, alpha, A, B, beta, C, bias);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }
    for (int index = 0; index < M * N; index++) {
        C[index] = fb_silu_scalar(C[index]);
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_gemm_fused_swish(int M, int N, int K,
                                 float alpha, const float *A, const float *B,
                                 float beta, float *C, const float *bias) {
    return fb_gemm_fused_silu(M, N, K, alpha, A, B, beta, C, bias);
}

FBR_EXPORT fb_status_t fb_gemm_fp8_e5m2(int M, int N, int K,
                              float alpha, const float *A, const float *B,
                              float beta, float *C) {
    return fb_lpgemm_fp32(M, N, K, alpha, A, B, beta, C);
}

FBR_EXPORT fb_status_t fb_gemm_fp8_e4m3_fp32_out(int M, int N, int K,
                                       const float *A, const float *B,
                                       float *C) {
    return fb_lpgemm_fp32(M, N, K, 1.0f, A, B, 0.0f, C);
}

FBR_EXPORT fb_status_t fb_gemm_fp8_e5m2_fp32_out(int M, int N, int K,
                                       const float *A, const float *B,
                                       float *C) {
    return fb_lpgemm_fp32(M, N, K, 1.0f, A, B, 0.0f, C);
}

FBR_EXPORT fb_status_t fb_gemm_int4_group_quant(int M, int N, int K,
                                     float alpha, const float *A, const float *B,
                                     float beta, float *C,
                                     const float *scales, const float *zeros,
                                     int group_size) {
    (void)scales; (void)zeros; (void)group_size;
    return fb_lpgemm_fp32(M, N, K, alpha, A, B, beta, C);
}

FBR_EXPORT fb_status_t fb_gemm_fused_relu_bf16(int M, int N, int K,
                                     float alpha, const void *A, const void *B,
                                     float beta, void *C, const void *bias) {
    return fb_gemm_bias_relu_bf16(M, N, K, alpha, A, B, beta, C, bias);
}

FBR_EXPORT fb_status_t fb_gemm_fused_gelu_bf16(int M, int N, int K,
                                     float alpha, const void *A, const void *B,
                                     float beta, void *C, const void *bias) {
    return fb_gemm_bias_gelu_bf16(M, N, K, alpha, A, B, beta, C, bias);
}

FBR_EXPORT fb_status_t fb_gemm_fused_silu_bf16(int M, int N, int K,
                                     float alpha, const void *A, const void *B,
                                     float beta, void *C, const void *bias) {
    fb_status_t status = fb_gemm_bias_bf16(M, N, K, alpha, A, B, beta, C, bias);
    if (status != FB_STATUS_SUCCESS) return status;
    float *Cf = (float *)C;
    for (int i = 0; i < M * N; i++) {
        float x = Cf[i];
        Cf[i] = x / (1.0f + expf(-x));
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_gemm_fused_swish_bf16(int M, int N, int K,
                                      float alpha, const void *A, const void *B,
                                      float beta, void *C, const void *bias) {
    return fb_gemm_fused_silu_bf16(M, N, K, alpha, A, B, beta, C, bias);
}

FBR_EXPORT fb_status_t fb_gemm_fused_scale_act(int M, int N, int K,
                                     float alpha, const float *A, const float *B,
                                     float beta, float *C, const float *bias,
                                     float scale, int activation_type) {
    fb_status_t status = fb_gemm_bias_fp32(M, N, K, alpha, A, B, beta, C, bias);
    if (status != FB_STATUS_SUCCESS) {
        return status;
    }

    for (int index = 0; index < M * N; index++) {
        float value = C[index] * scale;
        switch (activation_type) {
            case 1:
                value = value > 0.0f ? value : 0.0f;
                break;
            case 2:
                value = fb_gelu_scalar(value);
                break;
            case 3:
            case 4:
                value = fb_silu_scalar(value);
                break;
            default:
                break;
        }
        C[index] = value;
    }

    return FB_STATUS_SUCCESS;
}
