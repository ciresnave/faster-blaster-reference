/*
 * test_fb_gemm_unified_basic.c — 2×2 single-precision GEMM
 */
#include "fb_unified.h"
#include "test_common.h"

static float mishf_ref(float x) {
    if (x > 20.0f) {
        return x;
    }
    if (x < -20.0f) {
        return x * expf(x);
    }
    return x * tanhf(log1pf(expf(x)));
}

static void apply_row_layernorm_f(const float *input, float *output, int rows, int cols, const float *gamma,
                                  const float *beta_ln, float eps) {
    for (int i = 0; i < rows; ++i) {
        double mean = 0.0;
        double var = 0.0;
        for (int j = 0; j < cols; ++j) {
            mean += input[(i * cols) + j];
        }
        mean /= cols;
        for (int j = 0; j < cols; ++j) {
            double d = input[(i * cols) + j] - mean;
            var += d * d;
        }
        var /= cols;
        double inv = 1.0 / sqrt(var + eps);
        for (int j = 0; j < cols; ++j) {
            float scale = gamma ? gamma[j] : 1.0f;
            float shift = beta_ln ? beta_ln[j] : 0.0f;
            output[(i * cols) + j] = scale * (float)((input[(i * cols) + j] - mean) * inv) + shift;
        }
    }
}

static void assert_float_matrix_close(const float *actual, const float *expected, int m, int n, float tol,
                                      const char *name) {
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, i, j);
            ASSERT_EQ_FLT(actual[(i * n) + j], expected[(i * n) + j], tol, label);
        }
    }
}

static void assert_double_matrix_close(const double *actual, const double *expected, int m, int n, double tol,
                                       const char *name) {
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            char label[128];
            snprintf(label, sizeof(label), "%s[%d,%d]", name, i, j);
            ASSERT_EQ_DBL(actual[(i * n) + j], expected[(i * n) + j], tol, label);
        }
    }
}

static void assert_complex_vector_close(const float _Complex *actual, const float _Complex *expected, int n, float tol,
                                        const char *name) {
    for (int i = 0; i < n; ++i) {
        char label_real[128];
        char label_imag[128];
        snprintf(label_real, sizeof(label_real), "%s[%d].real", name, i);
        snprintf(label_imag, sizeof(label_imag), "%s[%d].imag", name, i);
        ASSERT_EQ_FLT(crealf(actual[i]), crealf(expected[i]), tol, label_real);
        ASSERT_EQ_FLT(cimagf(actual[i]), cimagf(expected[i]), tol, label_imag);
    }
}

int main(void) {
    printf("=== fb_gemm_unified tests ===\n");

    /*
     * C = A * B  with A = [[1,2],[3,4]], B = [[5,6],[7,8]]
     * Expected: C = [[1*5+2*7, 1*6+2*8],[3*5+4*7, 3*6+4*8]]
     *             = [[19, 22],[43, 50]]
     */
    float A[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float B[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    float C[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float alpha = 1.0f, beta = 0.0f;

    fb_status_t st =
        fb_gemm_unified(FB_PREC_FP32, FB_BATCH_SINGLE, 1, FB_FUSION_NONE, FB_FUSION_NONE, FB_LAYOUT_ROW_MAJOR,
                        FB_TRANS_NO, FB_TRANS_NO, 2, 2, 2, &alpha, A, 2, 0, B, 2, 0, &beta, C, 2, 0, NULL);

    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fb_gemm_unified status");
    ASSERT_EQ_FLT(C[0], 19.0f, 1e-4f, "C[0,0]=19");
    ASSERT_EQ_FLT(C[1], 22.0f, 1e-4f, "C[0,1]=22");
    ASSERT_EQ_FLT(C[2], 43.0f, 1e-4f, "C[1,0]=43");
    ASSERT_EQ_FLT(C[3], 50.0f, 1e-4f, "C[1,1]=50");

    /* FP32 strided batch with post-op activation */
    {
        float A_batch[8] = {
            1.0f, 2.0f, 3.0f, 4.0f, 2.0f, -1.0f, 0.0f, 3.0f,
        };
        float B_batch[8] = {
            5.0f, -6.0f, -7.0f, 8.0f, 1.0f, 4.0f, -2.0f, 5.0f,
        };
        float C_batch[8] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float expected[8] = {
            0.0f, 10.0f, 0.0f, 14.0f, 4.0f, 3.0f, 0.0f, 15.0f,
        };

        st = fb_gemm_unified(FB_PREC_FP32, FB_BATCH_STRIDED, 2, FB_FUSION_RELU, FB_FUSION_NONE, FB_LAYOUT_ROW_MAJOR,
                             FB_TRANS_NO, FB_TRANS_NO, 2, 2, 2, &alpha, A_batch, 2, 4, B_batch, 2, 4, &beta, C_batch, 2,
                             4, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp32 strided gemm status");
        assert_float_matrix_close(C_batch, expected, 4, 2, 1e-4f, "fp32 strided relu");
    }

    /* FP64 array batch with transpose */
    {
        double Ad0[4] = {1.0, 2.0, 3.0, 4.0};
        double Ad1[4] = {2.0, 0.0, 1.0, 3.0};
        double Bd0[4] = {5.0, 6.0, 7.0, 8.0};
        double Bd1[4] = {4.0, 1.0, -1.0, 2.0};
        double Cd0[4] = {0.0, 0.0, 0.0, 0.0};
        double Cd1[4] = {0.0, 0.0, 0.0, 0.0};
        const void *A_ptrs[2] = {Ad0, Ad1};
        const void *B_ptrs[2] = {Bd0, Bd1};
        void *C_ptrs[2] = {Cd0, Cd1};
        double alpha_d = 1.0;
        double beta_d = 0.0;
        double expected0[4] = {26.0, 30.0, 38.0, 44.0};
        double expected1[4] = {7.0, 4.0, -3.0, 6.0};

        st = fb_gemm_unified(FB_PREC_FP64, FB_BATCH_ARRAY, 2, FB_FUSION_NONE, FB_FUSION_NONE, FB_LAYOUT_ROW_MAJOR,
                             FB_TRANS_YES, FB_TRANS_NO, 2, 2, 2, &alpha_d, A_ptrs, 2, 0, B_ptrs, 2, 0, &beta_d, C_ptrs,
                             2, 0, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp64 array gemm status");
        assert_double_matrix_close(Cd0, expected0, 2, 2, 1e-12, "fp64 array batch0");
        assert_double_matrix_close(Cd1, expected1, 2, 2, 1e-12, "fp64 array batch1");
    }

    /* Complex strided batch uses the same batching logic */
    {
        float _Complex Ac[2] = {
            1.0f + 1.0f * _Complex_I,
            2.0f - 1.0f * _Complex_I,
        };
        float _Complex Bc[2] = {
            3.0f - 2.0f * _Complex_I,
            -1.0f + 4.0f * _Complex_I,
        };
        float _Complex Cc[2] = {0.0f + 0.0f * _Complex_I, 0.0f + 0.0f * _Complex_I};
        float _Complex alpha_c = 1.0f + 0.0f * _Complex_I;
        float _Complex beta_c = 0.0f + 0.0f * _Complex_I;
        float _Complex expected[2] = {
            5.0f + 1.0f * _Complex_I,
            2.0f + 9.0f * _Complex_I,
        };

        st = fb_gemm_unified(FB_PREC_C32, FB_BATCH_STRIDED, 2, FB_FUSION_NONE, FB_FUSION_NONE, FB_LAYOUT_ROW_MAJOR,
                             FB_TRANS_NO, FB_TRANS_NO, 1, 1, 1, &alpha_c, Ac, 1, 1, Bc, 1, 1, &beta_c, Cc, 1, 1, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "c32 strided gemm status");
        assert_complex_vector_close(Cc, expected, 2, 1e-4f, "c32 strided gemm");
    }

    /* Bias is broadcast per output column, not across the full matrix buffer */
    {
        float Ab[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float Bb[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
        float Cb[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float bias_storage[6] = {1.0f, 10.0f, 100.0f, 1000.0f, 10000.0f, 100000.0f};
        float expected[6] = {10.0f, 22.0f, 115.0f, 20.0f, 36.0f, 133.0f};
        fb_fusion_params_t fp = {0};
        fp.bias = bias_storage;

        st = fb_gemm_unified(FB_PREC_FP32, FB_BATCH_SINGLE, 1, FB_FUSION_BIAS, FB_FUSION_NONE, FB_LAYOUT_ROW_MAJOR,
                             FB_TRANS_NO, FB_TRANS_NO, 2, 3, 2, &alpha, Ab, 2, 0, Bb, 3, 0, &beta, Cb, 3, 0, &fp);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp32 bias fusion status");
        assert_float_matrix_close(Cb, expected, 2, 3, 1e-4f, "fp32 bias broadcast");
    }

    /* MISH post-op is supported for real GEMM outputs */
    {
        float Am[1] = {1.0f};
        float Bm[4] = {-2.0f, 0.0f, 1.0f, 3.0f};
        float Cm[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float expected[4] = {
            mishf_ref(-2.0f),
            mishf_ref(0.0f),
            mishf_ref(1.0f),
            mishf_ref(3.0f),
        };

        st = fb_gemm_unified(FB_PREC_FP32, FB_BATCH_SINGLE, 1, FB_FUSION_MISH, FB_FUSION_NONE, FB_LAYOUT_ROW_MAJOR,
                             FB_TRANS_NO, FB_TRANS_NO, 1, 4, 1, &alpha, Am, 1, 0, Bm, 4, 0, &beta, Cm, 4, 0, NULL);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp32 mish fusion status");
        assert_float_matrix_close(Cm, expected, 1, 4, 1e-4f, "fp32 mish fusion");
    }

    /* Bias + LayerNorm uses the second fusion slot and normalizes per row */
    {
        float Aln[4] = {1.0f, 2.0f, 3.0f, 4.0f};
        float Bln[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
        float Cln[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float biased[6] = {10.0f, 14.0f, 18.0f, 20.0f, 28.0f, 36.0f};
        float expected[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
        float bias_vec[3] = {1.0f, 2.0f, 3.0f};
        float gamma_ln[3] = {1.0f, 2.0f, 0.5f};
        float beta_ln[3] = {-1.0f, 0.0f, 1.0f};
        fb_fusion_params_t fp = {0};
        fp.bias = bias_vec;
        fp.gamma = gamma_ln;
        fp.beta_ln = beta_ln;
        fp.eps = 1e-6f;
        apply_row_layernorm_f(biased, expected, 2, 3, gamma_ln, beta_ln, fp.eps);

        st = fb_gemm_unified(FB_PREC_FP32, FB_BATCH_SINGLE, 1, FB_FUSION_BIAS, FB_FUSION_LAYERNORM, FB_LAYOUT_ROW_MAJOR,
                             FB_TRANS_NO, FB_TRANS_NO, 2, 3, 2, &alpha, Aln, 2, 0, Bln, 3, 0, &beta, Cln, 3, 0, &fp);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "fp32 bias layernorm status");
        assert_float_matrix_close(Cln, expected, 2, 3, 1e-4f, "fp32 bias layernorm");
    }

    /* Complex GEMM rejects unsupported fused post-ops instead of silently ignoring them */
    {
        float _Complex Ac_local[1] = {1.0f + 1.0f * _Complex_I};
        float _Complex Bc_local[1] = {2.0f + 0.0f * _Complex_I};
        float _Complex Cc_local[1] = {0.0f + 0.0f * _Complex_I};
        float _Complex alpha_c_local = 1.0f + 0.0f * _Complex_I;
        float _Complex beta_c_local = 0.0f + 0.0f * _Complex_I;
        fb_fusion_params_t fp = {0};
        fp.bias = &alpha;
        st = fb_gemm_unified(FB_PREC_C32, FB_BATCH_SINGLE, 1, FB_FUSION_BIAS, FB_FUSION_NONE, FB_LAYOUT_ROW_MAJOR,
                             FB_TRANS_NO, FB_TRANS_NO, 1, 1, 1, &alpha_c_local, Ac_local, 1, 0, Bc_local, 1, 0,
                             &beta_c_local, Cc_local, 1, 0, &fp);
        ASSERT_EQ_INT((int)st, (int)FB_STATUS_NOT_SUPPORTED, "complex fused post-op status");
    }

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
