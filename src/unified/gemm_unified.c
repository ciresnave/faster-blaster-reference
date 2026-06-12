/*
 * gemm_unified.c — fb_gemm_unified() implementation
 *
 * Dispatches to existing BLAS sgemm_/dgemm_/cgemm_/zgemm_ for FP32/FP64/C64/C128.
 * Applies activation fusion as a post-op element-wise loop.
 * BF16/FP16 are promoted to FP32 for computation, then demoted back.
 * FP8/INT8/INT4 return FB_STATUS_NOT_SUPPORTED.
 */
#include "fb_unified.h"
#include "prec_convert.h"  /* BF16/FP16 ↔ FP32 helpers */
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
 * Fused post-ops (applied in-place to C after GEMM)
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

static inline float mish_f(float x) {
    if (x > 20.0f) {
        return x;
    }
    if (x < -20.0f) {
        return x * expf(x);
    }
    return x * tanhf(log1pf(expf(x)));
}

static inline double mish_d(double x) {
    if (x > 40.0) {
        return x;
    }
    if (x < -40.0) {
        return x * exp(x);
    }
    return x * tanh(log1p(exp(x)));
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

static int fb_is_activation_fusion(fb_fusion_t fusion) {
    switch (fusion) {
    case FB_FUSION_RELU:
    case FB_FUSION_GELU:
    case FB_FUSION_SILU:
    case FB_FUSION_SWISH:
    case FB_FUSION_MISH:
    case FB_FUSION_TANH:
    case FB_FUSION_SIGMOID:
        return 1;
    default:
        return 0;
    }
}

static size_t fb_gemm_index(int row, int col, int ld, fb_layout_t layout) {
    if (layout == FB_LAYOUT_ROW_MAJOR) {
        return ((size_t)row * (size_t)ld) + (size_t)col;
    }
    return (size_t)row + ((size_t)col * (size_t)ld);
}

static void apply_single_fusion_s(int rows, int cols, int ld, fb_layout_t layout, float *C, fb_fusion_t fusion,
                                  const fb_fusion_params_t *fp) {
    switch (fusion) {
    case FB_FUSION_NONE:
        return;
    case FB_FUSION_RELU:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = relu_f(C[idx]);
            }
        break;
    case FB_FUSION_GELU:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = gelu_f(C[idx]);
            }
        break;
    case FB_FUSION_SILU:
    case FB_FUSION_SWISH:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = silu_f(C[idx]);
            }
        break;
    case FB_FUSION_MISH:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = mish_f(C[idx]);
            }
        break;
    case FB_FUSION_TANH:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = tanh_f(C[idx]);
            }
        break;
    case FB_FUSION_SIGMOID:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = sigmoid_f(C[idx]);
            }
        break;
    case FB_FUSION_BIAS:
        if (fp && fp->bias) {
            const float *bias = (const float *)fp->bias;
            for (int i = 0; i < rows; ++i)
                for (int j = 0; j < cols; ++j) {
                    size_t idx = fb_gemm_index(i, j, ld, layout);
                    C[idx] += bias[j];
                }
        }
        break;
    case FB_FUSION_RESIDUAL:
        if (fp && fp->residual) {
            const float *residual = (const float *)fp->residual;
            for (int i = 0; i < rows; ++i)
                for (int j = 0; j < cols; ++j) {
                    size_t idx = fb_gemm_index(i, j, ld, layout);
                    C[idx] += residual[idx];
                }
        }
        break;
    case FB_FUSION_LAYERNORM: {
        float eps = (fp && fp->eps > 0.0f) ? fp->eps : 1e-5f;
        const float *gamma = fp ? (const float *)fp->gamma : NULL;
        const float *beta_ln = fp ? (const float *)fp->beta_ln : NULL;
        for (int i = 0; i < rows; ++i) {
            double mean = 0.0;
            double var = 0.0;
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                mean += C[idx];
            }
            mean /= cols;
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                double d = C[idx] - mean;
                var += d * d;
            }
            var /= cols;
            double inv = 1.0 / sqrt(var + eps);
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                float scale = gamma ? gamma[j] : 1.0f;
                float shift = beta_ln ? beta_ln[j] : 0.0f;
                C[idx] = scale * (float)((C[idx] - mean) * inv) + shift;
            }
        }
    } break;
        break;
    default:
        break;
    }
}

static void apply_single_fusion_d(int rows, int cols, int ld, fb_layout_t layout, double *C, fb_fusion_t fusion,
                                  const fb_fusion_params_t *fp) {
    switch (fusion) {
    case FB_FUSION_NONE:
        return;
    case FB_FUSION_RELU:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = relu_d(C[idx]);
            }
        break;
    case FB_FUSION_GELU:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = gelu_d(C[idx]);
            }
        break;
    case FB_FUSION_SILU:
    case FB_FUSION_SWISH:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = silu_d(C[idx]);
            }
        break;
    case FB_FUSION_MISH:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = mish_d(C[idx]);
            }
        break;
    case FB_FUSION_TANH:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = tanh_d(C[idx]);
            }
        break;
    case FB_FUSION_SIGMOID:
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                C[idx] = sigmoid_d(C[idx]);
            }
        break;
    case FB_FUSION_BIAS:
        if (fp && fp->bias) {
            const double *bias = (const double *)fp->bias;
            for (int i = 0; i < rows; ++i)
                for (int j = 0; j < cols; ++j) {
                    size_t idx = fb_gemm_index(i, j, ld, layout);
                    C[idx] += bias[j];
                }
        }
        break;
    case FB_FUSION_RESIDUAL:
        if (fp && fp->residual) {
            const double *residual = (const double *)fp->residual;
            for (int i = 0; i < rows; ++i)
                for (int j = 0; j < cols; ++j) {
                    size_t idx = fb_gemm_index(i, j, ld, layout);
                    C[idx] += residual[idx];
                }
        }
        break;
    case FB_FUSION_LAYERNORM: {
        double eps = (fp && fp->eps > 0.0f) ? fp->eps : 1e-5;
        const double *gamma = fp ? (const double *)fp->gamma : NULL;
        const double *beta_ln = fp ? (const double *)fp->beta_ln : NULL;
        for (int i = 0; i < rows; ++i) {
            double mean = 0.0;
            double var = 0.0;
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                mean += C[idx];
            }
            mean /= cols;
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                double d = C[idx] - mean;
                var += d * d;
            }
            var /= cols;
            double inv = 1.0 / sqrt(var + eps);
            for (int j = 0; j < cols; ++j) {
                size_t idx = fb_gemm_index(i, j, ld, layout);
                double scale = gamma ? gamma[j] : 1.0;
                double shift = beta_ln ? beta_ln[j] : 0.0;
                C[idx] = scale * ((C[idx] - mean) * inv) + shift;
            }
        }
    } break;
        break;
    default:
        break;
    }
}

static void apply_fusions_s(int rows, int cols, int ld, fb_layout_t layout, float *C, fb_fusion_t fusion,
                            fb_fusion_t fusion2, const fb_fusion_params_t *fp) {
    if (fusion2 != FB_FUSION_NONE && fb_is_activation_fusion(fusion) && !fb_is_activation_fusion(fusion2)) {
        apply_single_fusion_s(rows, cols, ld, layout, C, fusion2, fp);
        apply_single_fusion_s(rows, cols, ld, layout, C, fusion, fp);
        return;
    }
    apply_single_fusion_s(rows, cols, ld, layout, C, fusion, fp);
    apply_single_fusion_s(rows, cols, ld, layout, C, fusion2, fp);
}

static void apply_fusions_d(int rows, int cols, int ld, fb_layout_t layout, double *C, fb_fusion_t fusion,
                            fb_fusion_t fusion2, const fb_fusion_params_t *fp) {
    if (fusion2 != FB_FUSION_NONE && fb_is_activation_fusion(fusion) && !fb_is_activation_fusion(fusion2)) {
        apply_single_fusion_d(rows, cols, ld, layout, C, fusion2, fp);
        apply_single_fusion_d(rows, cols, ld, layout, C, fusion, fp);
        return;
    }
    apply_single_fusion_d(rows, cols, ld, layout, C, fusion, fp);
    apply_single_fusion_d(rows, cols, ld, layout, C, fusion2, fp);
}

static size_t fb_gemm_precision_size(fb_precision_t precision) {
    switch (precision) {
    case FB_PREC_FP32:
        return sizeof(float);
    case FB_PREC_FP64:
        return sizeof(double);
    case FB_PREC_C32:
        return sizeof(float _Complex);
    case FB_PREC_C64:
        return sizeof(double _Complex);
    case FB_PREC_BF16:
    case FB_PREC_FP16:
        return sizeof(uint16_t);
    default:
        return 0;
    }
}

static fb_status_t fb_gemm_unified_single(fb_precision_t precision, fb_fusion_t fusion, fb_fusion_t fusion2,
                                          fb_layout_t layout, fb_transpose_t trans_a, fb_transpose_t trans_b, size_t m,
                                          size_t n, size_t k, const void *alpha, const void *a_data, size_t lda,
                                          const void *b_data, size_t ldb, const void *beta, void *c_data, size_t ldc,
                                          const fb_fusion_params_t *fparams) {
    const void *alpha_ptr = alpha;
    const void *beta_ptr = beta;
    const void *A = a_data;
    const void *B = b_data;
    void *C = c_data;
    int im = (int)m;
    int in_ = (int)n;
    int ik = (int)k;
    int ilda = (int)lda;
    int ildb = (int)ldb;
    int ildc = (int)ldc;
    char ta = (trans_a == FB_TRANS_YES) ? 'T' : (trans_a == FB_TRANS_CONJ) ? 'C' : 'N';
    char tb = (trans_b == FB_TRANS_YES) ? 'T' : (trans_b == FB_TRANS_CONJ) ? 'C' : 'N';

    if (!A || !B || !C) {
        return FB_STATUS_INVALID_ARG;
    }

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
        apply_fusions_s((int)m, (int)n, (int)ldc, layout, (float *)C, fusion, fusion2, fparams);
        return FB_STATUS_SUCCESS;
    }
    case FB_PREC_FP64: {
        double a64 = alpha_ptr ? *(const double *)alpha_ptr : 1.0;
        double b64 = beta_ptr ? *(const double *)beta_ptr : 0.0;
        dgemm_(&ta, &tb, &im, &in_, &ik, &a64, (const double *)A, &ilda, (const double *)B, &ildb, &b64, (double *)C,
               &ildc);
        apply_fusions_d((int)m, (int)n, (int)ldc, layout, (double *)C, fusion, fusion2, fparams);
        return FB_STATUS_SUCCESS;
    }
    case FB_PREC_C32: {
        if (fusion != FB_FUSION_NONE || fusion2 != FB_FUSION_NONE) {
            return FB_STATUS_NOT_SUPPORTED;
        }
        float _Complex ac = alpha_ptr ? *(const float _Complex *)alpha_ptr : 1.0f;
        float _Complex bc = beta_ptr ? *(const float _Complex *)beta_ptr : 0.0f;
        cgemm_(&ta, &tb, &im, &in_, &ik, &ac, (const float _Complex *)A, &ilda, (const float _Complex *)B, &ildb, &bc,
               (float _Complex *)C, &ildc);
        return FB_STATUS_SUCCESS;
    }
    case FB_PREC_C64: {
        if (fusion != FB_FUSION_NONE || fusion2 != FB_FUSION_NONE) {
            return FB_STATUS_NOT_SUPPORTED;
        }
        double _Complex az = alpha_ptr ? *(const double _Complex *)alpha_ptr : 1.0;
        double _Complex bz = beta_ptr ? *(const double _Complex *)beta_ptr : 0.0;
        zgemm_(&ta, &tb, &im, &in_, &ik, &az, (const double _Complex *)A, &ilda, (const double _Complex *)B, &ildb, &bz,
               (double _Complex *)C, &ildc);
        return FB_STATUS_SUCCESS;
    }
    case FB_PREC_BF16:
    case FB_PREC_FP16: {
        int total_A = im * ik;
        int total_B = ik * in_;
        int total_C = im * in_;
        float *Af = (precision == FB_PREC_BF16) ? expand_bf16(A, total_A) : expand_fp16(A, total_A);
        float *Bf = (precision == FB_PREC_BF16) ? expand_bf16(B, total_B) : expand_fp16(B, total_B);
        float *Cf = (precision == FB_PREC_BF16) ? expand_bf16(C, total_C) : expand_fp16(C, total_C);
        if (!Af || !Bf || !Cf) {
            free(Af);
            free(Bf);
            free(Cf);
            return FB_STATUS_ALLOC_FAILED;
        }
        float a32 = alpha_ptr ? *(const float *)alpha_ptr : 1.0f;
        float b32 = beta_ptr ? *(const float *)beta_ptr : 0.0f;
        sgemm_(&ta, &tb, &im, &in_, &ik, &a32, Af, &ilda, Bf, &ildb, &b32, Cf, &ildc);
        apply_fusions_s((int)m, (int)n, (int)ldc, layout, Cf, fusion, fusion2, fparams);
        if (precision == FB_PREC_BF16) {
            compress_bf16(Cf, C, total_C);
        } else {
            compress_fp16(Cf, C, total_C);
        }
        free(Af);
        free(Bf);
        free(Cf);
        return FB_STATUS_SUCCESS;
    }
    default:
        return FB_STATUS_NOT_SUPPORTED;
    }
}

/* BF16/FP16 conversion helpers come from prec_convert.h */

/* =========================================================================
 * Public API
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_gemm_unified(fb_precision_t precision, fb_batch_mode_t batch_mode, size_t batch_count,
                                       fb_fusion_t fusion, fb_fusion_t fusion2, fb_layout_t layout,
                                       fb_transpose_t trans_a, fb_transpose_t trans_b, size_t m, size_t n, size_t k,
                                       const void *alpha, const void *a_data, size_t lda, size_t stride_a,
                                       const void *b_data, size_t ldb, size_t stride_b, const void *beta, void *c_data,
                                       size_t ldc, size_t stride_c, const fb_fusion_params_t *fparams) {
    (void)fusion2;
    if (!a_data || !b_data || !c_data) {
        return FB_STATUS_INVALID_ARG;
    }

    if (batch_mode == FB_BATCH_SINGLE) {
        return fb_gemm_unified_single(precision, fusion, fusion2, layout, trans_a, trans_b, m, n, k, alpha, a_data, lda,
                                      b_data, ldb, beta, c_data, ldc, fparams);
    }

    size_t effective_batch_count = batch_count == 0 ? 1 : batch_count;
    if (batch_mode == FB_BATCH_ARRAY) {
        const void *const *A_array = (const void *const *)a_data;
        const void *const *B_array = (const void *const *)b_data;
        void *const *C_array = (void *const *)c_data;
        for (size_t batch = 0; batch < effective_batch_count; ++batch) {
            if (!A_array[batch] || !B_array[batch] || !C_array[batch]) {
                return FB_STATUS_INVALID_ARG;
            }
            fb_status_t st =
                fb_gemm_unified_single(precision, fusion, fusion2, layout, trans_a, trans_b, m, n, k, alpha,
                                       A_array[batch], lda, B_array[batch], ldb, beta, C_array[batch], ldc, fparams);
            if (st != FB_STATUS_SUCCESS) {
                return st;
            }
        }
        return FB_STATUS_SUCCESS;
    }

    if (batch_mode != FB_BATCH_STRIDED) {
        return FB_STATUS_NOT_SUPPORTED;
    }

    size_t elem_size = fb_gemm_precision_size(precision);
    if (elem_size == 0) {
        return FB_STATUS_NOT_SUPPORTED;
    }

    const unsigned char *A_base = (const unsigned char *)a_data;
    const unsigned char *B_base = (const unsigned char *)b_data;
    unsigned char *C_base = (unsigned char *)c_data;

    for (size_t batch = 0; batch < effective_batch_count; ++batch) {
        const void *A_batch = A_base + (batch * stride_a * elem_size);
        const void *B_batch = B_base + (batch * stride_b * elem_size);
        void *C_batch = C_base + (batch * stride_c * elem_size);
        fb_status_t st = fb_gemm_unified_single(precision, fusion, fusion2, layout, trans_a, trans_b, m, n, k, alpha,
                                                A_batch, lda, B_batch, ldb, beta, C_batch, ldc, fparams);
        if (st != FB_STATUS_SUCCESS) {
            return st;
        }
    }

    return FB_STATUS_SUCCESS;
}
