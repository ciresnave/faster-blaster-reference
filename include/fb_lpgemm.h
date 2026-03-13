/**
 * fb_lpgemm.h — Low-Precision GEMM & Quantization (Section 16)
 *
 * All operations are convenience aliases to fb_gemm_unified() with
 * precision and fusion flags.  This header declares the alias functions
 * so they exist as linkable symbols in the reference library.
 */
#ifndef FB_LPGEMM_H
#define FB_LPGEMM_H

#include "fbr_export.h"

#include <stdint.h>
#include <stddef.h>

#include "fb_rng.h"    /* fb_status_t */
#include "fb_unified.h" /* fb_gemm_unified, enums */

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * 16.1 LPGEMM — low-precision, single GEMM
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_lpgemm_fp32(int M, int N, int K,
                            float alpha, const float *A, const float *B,
                            float beta, float *C);
FBR_EXPORT fb_status_t fb_lpgemm_bf16(int M, int N, int K,
                            float alpha, const void *A, const void *B,
                            float beta, float *C);
FBR_EXPORT fb_status_t fb_lpgemm_bf16_bf16(int M, int N, int K,
                                 float alpha, const void *A, const void *B,
                                 float beta, void *C);
FBR_EXPORT fb_status_t fb_lpgemm_int8(int M, int N, int K,
                            float alpha, const int8_t *A, const int8_t *B,
                            float beta, int32_t *C);
FBR_EXPORT fb_status_t fb_lpgemm_int8_fp32(int M, int N, int K,
                                 float alpha, const int8_t *A, const int8_t *B,
                                 float beta, float *C, float scale);

/* =========================================================================
 * 16.1b Batch GEMM aliases
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_batch_gemm_fp32(int batch, int M, int N, int K,
                                float alpha, const float **A, const float **B,
                                float beta, float **C);
FBR_EXPORT fb_status_t fb_batch_gemm_bf16(int batch, int M, int N, int K,
                                float alpha, const void **A, const void **B,
                                float beta, void **C);
FBR_EXPORT fb_status_t fb_batch_gemm_int8(int batch, int M, int N, int K,
                                float alpha, const int8_t **A, const int8_t **B,
                                float beta, int32_t **C);

FBR_EXPORT fb_status_t fb_batch_gemm_strided_fp32(int batch, int M, int N, int K,
                                        float alpha, const float *A, int strideA,
                                        const float *B, int strideB,
                                        float beta, float *C, int strideC);
FBR_EXPORT fb_status_t fb_batch_gemm_strided_bf16(int batch, int M, int N, int K,
                                        float alpha, const void *A, int strideA,
                                        const void *B, int strideB,
                                        float beta, void *C, int strideC);
FBR_EXPORT fb_status_t fb_batch_gemm_strided_int8(int batch, int M, int N, int K,
                                        float alpha, const int8_t *A, int strideA,
                                        const int8_t *B, int strideB,
                                        float beta, int32_t *C, int strideC);

/* Asymmetric quantized GEMM */
FBR_EXPORT fb_status_t fb_qgemm_int8_asymmetric(int M, int N, int K,
                                      const int8_t *A, const int8_t *B,
                                      int32_t *C,
                                      float scale_A, float scale_B,
                                      int32_t zero_point_A,
                                      int32_t zero_point_B);

/* =========================================================================
 * 16.2 Fused GEMM+Bias aliases
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_gemm_bias_fp32(int M, int N, int K,
                               float alpha, const float *A, const float *B,
                               float beta, float *C, const float *bias);
FBR_EXPORT fb_status_t fb_gemm_bias_bf16(int M, int N, int K,
                               float alpha, const void *A, const void *B,
                               float beta, void *C, const void *bias);
FBR_EXPORT fb_status_t fb_gemm_bias_int8(int M, int N, int K,
                               float alpha, const int8_t *A, const int8_t *B,
                               float beta, int32_t *C, const int32_t *bias);

FBR_EXPORT fb_status_t fb_gemm_bias_relu_fp32(int M, int N, int K,
                                    float alpha, const float *A, const float *B,
                                    float beta, float *C, const float *bias);
FBR_EXPORT fb_status_t fb_gemm_bias_gelu_fp32(int M, int N, int K,
                                    float alpha, const float *A, const float *B,
                                    float beta, float *C, const float *bias);
FBR_EXPORT fb_status_t fb_gemm_bias_sigmoid_fp32(int M, int N, int K,
                                       float alpha, const float *A, const float *B,
                                       float beta, float *C, const float *bias);
FBR_EXPORT fb_status_t fb_gemm_bias_tanh_fp32(int M, int N, int K,
                                    float alpha, const float *A, const float *B,
                                    float beta, float *C, const float *bias);

FBR_EXPORT fb_status_t fb_gemm_bias_relu_bf16(int M, int N, int K,
                                    float alpha, const void *A, const void *B,
                                    float beta, void *C, const void *bias);
FBR_EXPORT fb_status_t fb_gemm_bias_gelu_bf16(int M, int N, int K,
                                    float alpha, const void *A, const void *B,
                                    float beta, void *C, const void *bias);
FBR_EXPORT fb_status_t fb_gemm_bias_sigmoid_bf16(int M, int N, int K,
                                       float alpha, const void *A, const void *B,
                                       float beta, void *C, const void *bias);
FBR_EXPORT fb_status_t fb_gemm_bias_tanh_bf16(int M, int N, int K,
                                    float alpha, const void *A, const void *B,
                                    float beta, void *C, const void *bias);

FBR_EXPORT fb_status_t fb_qgemm_bias_relu_int8(int M, int N, int K,
                                     const int8_t *A, const int8_t *B,
                                     const int32_t *bias, int32_t *C,
                                     float scale);
FBR_EXPORT fb_status_t fb_qgemm_bias_gelu_int8(int M, int N, int K,
                                     const int8_t *A, const int8_t *B,
                                     const int32_t *bias, int32_t *C,
                                     float scale);

FBR_EXPORT fb_status_t fb_gemm_bias_residual_relu_fp32(int M, int N, int K,
                                             float alpha, const float *A,
                                             const float *B, float beta,
                                             float *C, const float *bias,
                                             const float *residual);
FBR_EXPORT fb_status_t fb_gemm_bias_residual_relu_bf16(int M, int N, int K,
                                             float alpha, const void *A,
                                             const void *B, float beta,
                                             void *C, const void *bias,
                                             const void *residual);

FBR_EXPORT fb_status_t fb_gemm_bias_layernorm_fp32(int M, int N, int K,
                                         float alpha, const float *A,
                                         const float *B, float beta,
                                         float *C, const float *bias,
                                         const float *gamma, const float *beta_ln,
                                         float eps);
FBR_EXPORT fb_status_t fb_gemm_bias_layernorm_bf16(int M, int N, int K,
                                         float alpha, const void *A,
                                         const void *B, float beta,
                                         void *C, const void *bias,
                                         const float *gamma, const float *beta_ln,
                                         float eps);

/* =========================================================================
 * Generic convenience aliases (appendix symbols)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_gemm_fp8_e4m3(int M, int N, int K,
                              float alpha, const float *A, const float *B,
                              float beta, float *C);
FBR_EXPORT fb_status_t fb_gemm_fp8_e5m2(int M, int N, int K,
                              float alpha, const float *A, const float *B,
                              float beta, float *C);
FBR_EXPORT fb_status_t fb_gemm_fp8_e4m3_fp32_out(int M, int N, int K,
                                       const float *A, const float *B, float *C);
FBR_EXPORT fb_status_t fb_gemm_fp8_e5m2_fp32_out(int M, int N, int K,
                                       const float *A, const float *B, float *C);
FBR_EXPORT fb_status_t fb_gemm_int4(int M, int N, int K,
                          float alpha, const float *A, const float *B,
                          float beta, float *C);
FBR_EXPORT fb_status_t fb_gemm_int4_group_quant(int M, int N, int K,
                                     float alpha, const float *A, const float *B,
                                     float beta, float *C,
                                     const float *scales, const float *zeros,
                                     int group_size);

FBR_EXPORT fb_status_t fb_gemm_fused_bias_add(int M, int N, int K,
                                    float alpha, const float *A, const float *B,
                                    float beta, float *C, const float *bias);
FBR_EXPORT fb_status_t fb_gemm_fused_relu(int M, int N, int K,
                                float alpha, const float *A, const float *B,
                                float beta, float *C, const float *bias);
FBR_EXPORT fb_status_t fb_gemm_fused_gelu(int M, int N, int K,
                                float alpha, const float *A, const float *B,
                                float beta, float *C, const float *bias);
FBR_EXPORT fb_status_t fb_gemm_fused_silu(int M, int N, int K,
                                float alpha, const float *A, const float *B,
                                float beta, float *C, const float *bias);
FBR_EXPORT fb_status_t fb_gemm_fused_swish(int M, int N, int K,
                                 float alpha, const float *A, const float *B,
                                 float beta, float *C, const float *bias);
FBR_EXPORT fb_status_t fb_gemm_fused_scale_act(int M, int N, int K,
                                     float alpha, const float *A, const float *B,
                                     float beta, float *C, const float *bias,
                                     float scale, int activation_type);
FBR_EXPORT fb_status_t fb_gemm_fused_relu_bf16(int M, int N, int K,
                                     float alpha, const void *A, const void *B,
                                     float beta, void *C, const void *bias);
FBR_EXPORT fb_status_t fb_gemm_fused_gelu_bf16(int M, int N, int K,
                                     float alpha, const void *A, const void *B,
                                     float beta, void *C, const void *bias);
FBR_EXPORT fb_status_t fb_gemm_fused_silu_bf16(int M, int N, int K,
                                     float alpha, const void *A, const void *B,
                                     float beta, void *C, const void *bias);
FBR_EXPORT fb_status_t fb_gemm_fused_swish_bf16(int M, int N, int K,
                                      float alpha, const void *A, const void *B,
                                      float beta, void *C, const void *bias);

#ifdef __cplusplus
}
#endif

#endif /* FB_LPGEMM_H */
