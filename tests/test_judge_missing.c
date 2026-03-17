#include <stdio.h>
#include <stdlib.h>
#include "test_common.h"

void test_judge_missing_operations(void) {
    TEST_SUITE("Judge Missing Operations");
    TEST_CASE("cgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_batch is unimplemented");
    }
    TEST_CASE("cgemm_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "cgemm_strided is unimplemented");
    }
    TEST_CASE("dgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_batch is unimplemented");
    }
    TEST_CASE("dgemm_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "dgemm_strided is unimplemented");
    }
    TEST_CASE("fb_adaptiveavgpool2d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_adaptiveavgpool2d_forward is unimplemented");
    }
    TEST_CASE("fb_agglomerative_clustering (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_agglomerative_clustering is unimplemented");
    }
    TEST_CASE("fb_argsort_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_argsort_d is unimplemented");
    }
    TEST_CASE("fb_argsort_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_argsort_s is unimplemented");
    }
    TEST_CASE("fb_avgpool2d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_avgpool2d_forward is unimplemented");
    }
    TEST_CASE("fb_batch_norm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_batch_norm_forward is unimplemented");
    }
    TEST_CASE("fb_bspline_eval (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_bspline_eval is unimplemented");
    }
    TEST_CASE("fb_clamp_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_clamp_d is unimplemented");
    }
    TEST_CASE("fb_clamp_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_clamp_s is unimplemented");
    }
    TEST_CASE("fb_compress_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_compress_d is unimplemented");
    }
    TEST_CASE("fb_compress_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_compress_s is unimplemented");
    }
    TEST_CASE("fb_conv2d_backward_bias (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_conv2d_backward_bias is unimplemented");
    }
    TEST_CASE("fb_conv2d_backward_data (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_conv2d_backward_data is unimplemented");
    }
    TEST_CASE("fb_conv2d_backward_weight (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_conv2d_backward_weight is unimplemented");
    }
    TEST_CASE("fb_conv2d_depthwise_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_conv2d_depthwise_forward is unimplemented");
    }
    TEST_CASE("fb_conv2d_dilated_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_conv2d_dilated_forward is unimplemented");
    }
    TEST_CASE("fb_conv2d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_conv2d_forward is unimplemented");
    }
    TEST_CASE("fb_conv2d_grouped_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_conv2d_grouped_forward is unimplemented");
    }
    TEST_CASE("fb_conv2d_transposed_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_conv2d_transposed_forward is unimplemented");
    }
    TEST_CASE("fb_conv3d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_conv3d_forward is unimplemented");
    }
    TEST_CASE("fb_copysign (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_copysign is unimplemented");
    }
    TEST_CASE("fb_dbscan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dbscan is unimplemented");
    }
    TEST_CASE("fb_decision_tree_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_decision_tree_destroy is unimplemented");
    }
    TEST_CASE("fb_decision_tree_prune (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_decision_tree_prune is unimplemented");
    }
    TEST_CASE("fb_dropout_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_dropout_forward is unimplemented");
    }
    TEST_CASE("fb_einsum_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_einsum_d is unimplemented");
    }
    TEST_CASE("fb_elastic_net_regression (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_elastic_net_regression is unimplemented");
    }
    TEST_CASE("fb_elu_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_elu_backward is unimplemented");
    }
    TEST_CASE("fb_elu_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_elu_forward is unimplemented");
    }
    TEST_CASE("fb_fft_autocorrelation (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_autocorrelation is unimplemented");
    }
    TEST_CASE("fb_fft_bluestein_c2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_bluestein_c2c is unimplemented");
    }
    TEST_CASE("fb_fft_bluestein_r2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_bluestein_r2c is unimplemented");
    }
    TEST_CASE("fb_fft_c2c_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_c2c_1d is unimplemented");
    }
    TEST_CASE("fb_fft_chirpz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_chirpz is unimplemented");
    }
    TEST_CASE("fb_fft_convolve (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_convolve is unimplemented");
    }
    TEST_CASE("fb_fft_cross_correlation (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_cross_correlation is unimplemented");
    }
    TEST_CASE("fb_fft_execute (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute is unimplemented");
    }
    TEST_CASE("fb_fft_execute_c2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_c2c is unimplemented");
    }
    TEST_CASE("fb_fft_execute_c2r (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_c2r is unimplemented");
    }
    TEST_CASE("fb_fft_execute_r2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_execute_r2c is unimplemented");
    }
    TEST_CASE("fb_fft_next_fast_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_next_fast_size is unimplemented");
    }
    TEST_CASE("fb_fft_plan_c2c_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_1d is unimplemented");
    }
    TEST_CASE("fb_fft_plan_c2c_1d_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_1d_batch is unimplemented");
    }
    TEST_CASE("fb_fft_plan_c2c_2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_2d is unimplemented");
    }
    TEST_CASE("fb_fft_plan_c2c_3d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_3d is unimplemented");
    }
    TEST_CASE("fb_fft_plan_c2c_nd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2c_nd is unimplemented");
    }
    TEST_CASE("fb_fft_plan_c2r_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2r_1d is unimplemented");
    }
    TEST_CASE("fb_fft_plan_c2r_2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2r_2d is unimplemented");
    }
    TEST_CASE("fb_fft_plan_c2r_3d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2r_3d is unimplemented");
    }
    TEST_CASE("fb_fft_plan_c2r_nd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_c2r_nd is unimplemented");
    }
    TEST_CASE("fb_fft_plan_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_destroy is unimplemented");
    }
    TEST_CASE("fb_fft_plan_r2c_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_r2c_1d is unimplemented");
    }
    TEST_CASE("fb_fft_plan_r2c_2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_r2c_2d is unimplemented");
    }
    TEST_CASE("fb_fft_plan_r2c_3d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_r2c_3d is unimplemented");
    }
    TEST_CASE("fb_fft_plan_r2c_nd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_plan_r2c_nd is unimplemented");
    }
    TEST_CASE("fb_fft_power_spectrum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_power_spectrum is unimplemented");
    }
    TEST_CASE("fb_fft_set_normalise (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fft_set_normalise is unimplemented");
    }
    TEST_CASE("fb_ffts_autocorrelation (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_autocorrelation is unimplemented");
    }
    TEST_CASE("fb_ffts_bluestein_c2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_bluestein_c2c is unimplemented");
    }
    TEST_CASE("fb_ffts_bluestein_r2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_bluestein_r2c is unimplemented");
    }
    TEST_CASE("fb_ffts_c2c_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_c2c_1d is unimplemented");
    }
    TEST_CASE("fb_ffts_chirpz (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_chirpz is unimplemented");
    }
    TEST_CASE("fb_ffts_convolve (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_convolve is unimplemented");
    }
    TEST_CASE("fb_ffts_cross_correlation (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_cross_correlation is unimplemented");
    }
    TEST_CASE("fb_ffts_execute_c2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_execute_c2c is unimplemented");
    }
    TEST_CASE("fb_ffts_execute_c2r (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_execute_c2r is unimplemented");
    }
    TEST_CASE("fb_ffts_execute_r2c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_execute_r2c is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_c2c_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_1d is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_c2c_1d_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_1d_batch is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_c2c_2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_2d is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_c2c_3d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_3d is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_c2c_nd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2c_nd is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_c2r_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2r_1d is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_c2r_2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2r_2d is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_c2r_3d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2r_3d is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_c2r_nd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_c2r_nd is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_r2c_1d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_1d is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_r2c_1d_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_1d_batch is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_r2c_2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_2d is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_r2c_3d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_3d is unimplemented");
    }
    TEST_CASE("fb_ffts_plan_r2c_nd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_plan_r2c_nd is unimplemented");
    }
    TEST_CASE("fb_ffts_power_spectrum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ffts_power_spectrum is unimplemented");
    }
    TEST_CASE("fb_flash_attention_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_flash_attention_backward is unimplemented");
    }
    TEST_CASE("fb_flash_attention_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_flash_attention_forward is unimplemented");
    }
    TEST_CASE("fb_fused_conv_batchnorm_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fused_conv_batchnorm_relu is unimplemented");
    }
    TEST_CASE("fb_fused_conv_bias_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fused_conv_bias_relu is unimplemented");
    }
    TEST_CASE("fb_fused_linear_gelu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fused_linear_gelu is unimplemented");
    }
    TEST_CASE("fb_fused_linear_relu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fused_linear_relu is unimplemented");
    }
    TEST_CASE("fb_fused_residual_block (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_fused_residual_block is unimplemented");
    }
    TEST_CASE("fb_gather_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gather_d is unimplemented");
    }
    TEST_CASE("fb_gather_i32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gather_i32 is unimplemented");
    }
    TEST_CASE("fb_gather_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gather_s is unimplemented");
    }
    TEST_CASE("fb_gelu_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gelu_backward is unimplemented");
    }
    TEST_CASE("fb_gelu_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gelu_forward is unimplemented");
    }
    TEST_CASE("fb_gemm_fp8_e4m3_fp32_out (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fp8_e4m3_fp32_out is unimplemented");
    }
    TEST_CASE("fb_gemm_fp8_e5m2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fp8_e5m2 is unimplemented");
    }
    TEST_CASE("fb_gemm_fp8_e5m2_fp32_out (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fp8_e5m2_fp32_out is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_gelu_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_gelu_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_relu_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_relu_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_silu_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_silu_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_fused_swish_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_fused_swish_bf16 is unimplemented");
    }
    TEST_CASE("fb_gemm_int4_group_quant (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gemm_int4_group_quant is unimplemented");
    }
    TEST_CASE("fb_globalavgpool2d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_globalavgpool2d_forward is unimplemented");
    }
    TEST_CASE("fb_gmm_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gmm_fit is unimplemented");
    }
    TEST_CASE("fb_gmp_version (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gmp_version is unimplemented");
    }
    TEST_CASE("fb_gradient_boosting_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gradient_boosting_fit is unimplemented");
    }
    TEST_CASE("fb_group_norm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_group_norm_forward is unimplemented");
    }
    TEST_CASE("fb_gru_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gru_backward is unimplemented");
    }
    TEST_CASE("fb_gru_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_gru_forward is unimplemented");
    }
    TEST_CASE("fb_hierarchical_clustering (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_hierarchical_clustering is unimplemented");
    }
    TEST_CASE("fb_histogram_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_histogram_d is unimplemented");
    }
    TEST_CASE("fb_histogram_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_histogram_s is unimplemented");
    }
    TEST_CASE("fb_histogram_u32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_histogram_u32 is unimplemented");
    }
    TEST_CASE("fb_instance_norm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_instance_norm_forward is unimplemented");
    }
    TEST_CASE("fb_isdenormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_isdenormal is unimplemented");
    }
    TEST_CASE("fb_isfinite (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_isfinite is unimplemented");
    }
    TEST_CASE("fb_isinf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_isinf is unimplemented");
    }
    TEST_CASE("fb_isnan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_isnan is unimplemented");
    }
    TEST_CASE("fb_isnormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_isnormal is unimplemented");
    }
    TEST_CASE("fb_kmeans (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_kmeans is unimplemented");
    }
    TEST_CASE("fb_lasso_regression (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lasso_regression is unimplemented");
    }
    TEST_CASE("fb_layer_norm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_layer_norm_forward is unimplemented");
    }
    TEST_CASE("fb_leaky_relu_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_leaky_relu_backward is unimplemented");
    }
    TEST_CASE("fb_leaky_relu_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_leaky_relu_forward is unimplemented");
    }
    TEST_CASE("fb_linear_regression (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_linear_regression is unimplemented");
    }
    TEST_CASE("fb_log_softmax_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_log_softmax_forward is unimplemented");
    }
    TEST_CASE("fb_logistic_regression (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_logistic_regression is unimplemented");
    }
    TEST_CASE("fb_lstm_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lstm_backward is unimplemented");
    }
    TEST_CASE("fb_lstm_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_lstm_forward is unimplemented");
    }
    TEST_CASE("fb_maxpool2d_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_maxpool2d_forward is unimplemented");
    }
    TEST_CASE("fb_mish_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_mish_backward is unimplemented");
    }
    TEST_CASE("fb_mish_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_mish_forward is unimplemented");
    }
    TEST_CASE("fb_mpfr_config_custom (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_mpfr_config_custom is unimplemented");
    }
    TEST_CASE("fb_mpfr_config_default (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_mpfr_config_default is unimplemented");
    }
    TEST_CASE("fb_mpfr_config_high (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_mpfr_config_high is unimplemented");
    }
    TEST_CASE("fb_mpfr_config_validate (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_mpfr_config_validate is unimplemented");
    }
    TEST_CASE("fb_mpfr_version (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_mpfr_version is unimplemented");
    }
    TEST_CASE("fb_multi_head_attention (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_multi_head_attention is unimplemented");
    }
    TEST_CASE("fb_nccl_reducescatter_segmented (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_reducescatter_segmented is unimplemented");
    }
    TEST_CASE("fb_nccl_sendrecv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nccl_sendrecv is unimplemented");
    }
    TEST_CASE("fb_nextafter (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_nextafter is unimplemented");
    }
    TEST_CASE("fb_norm_unified (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_norm_unified is unimplemented");
    }
    TEST_CASE("fb_normalize_l2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_normalize_l2 is unimplemented");
    }
    TEST_CASE("fb_operation_config_custom (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_operation_config_custom is unimplemented");
    }
    TEST_CASE("fb_operation_config_default (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_operation_config_default is unimplemented");
    }
    TEST_CASE("fb_operation_config_validate (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_operation_config_validate is unimplemented");
    }
    TEST_CASE("fb_pca_destroy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_destroy is unimplemented");
    }
    TEST_CASE("fb_pca_incremental_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_incremental_fit is unimplemented");
    }
    TEST_CASE("fb_pca_kernel_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_pca_kernel_fit is unimplemented");
    }
    TEST_CASE("fb_polynomial_spline_eval (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_polynomial_spline_eval is unimplemented");
    }
    TEST_CASE("fb_polynomial_spline_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_polynomial_spline_fit is unimplemented");
    }
    TEST_CASE("fb_precision_base (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_precision_base is unimplemented");
    }
    TEST_CASE("fb_precision_cleanup (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_precision_cleanup is unimplemented");
    }
    TEST_CASE("fb_precision_get_preset (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_precision_get_preset is unimplemented");
    }
    TEST_CASE("fb_precision_init (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_precision_init is unimplemented");
    }
    TEST_CASE("fb_precision_is_complex (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_precision_is_complex is unimplemented");
    }
    TEST_CASE("fb_precision_is_gmp_mpfr_enabled (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_precision_is_gmp_mpfr_enabled is unimplemented");
    }
    TEST_CASE("fb_precision_is_initialized (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_precision_is_initialized is unimplemented");
    }
    TEST_CASE("fb_precision_list_presets (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_precision_list_presets is unimplemented");
    }
    TEST_CASE("fb_precision_size (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_precision_size is unimplemented");
    }
    TEST_CASE("fb_prim_binary_search (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_binary_search is unimplemented");
    }
    TEST_CASE("fb_prim_count (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_count is unimplemented");
    }
    TEST_CASE("fb_prim_count_if (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_count_if is unimplemented");
    }
    TEST_CASE("fb_prim_equal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_equal is unimplemented");
    }
    TEST_CASE("fb_prim_fill (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_fill is unimplemented");
    }
    TEST_CASE("fb_prim_find (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_find is unimplemented");
    }
    TEST_CASE("fb_prim_generate (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_generate is unimplemented");
    }
    TEST_CASE("fb_prim_lower_bound (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_lower_bound is unimplemented");
    }
    TEST_CASE("fb_prim_mismatch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_mismatch is unimplemented");
    }
    TEST_CASE("fb_prim_sequence (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_sequence is unimplemented");
    }
    TEST_CASE("fb_prim_set_difference (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_set_difference is unimplemented");
    }
    TEST_CASE("fb_prim_set_intersection (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_set_intersection is unimplemented");
    }
    TEST_CASE("fb_prim_set_union (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_set_union is unimplemented");
    }
    TEST_CASE("fb_prim_shuffle_down (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_shuffle_down is unimplemented");
    }
    TEST_CASE("fb_prim_shuffle_xor (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_shuffle_xor is unimplemented");
    }
    TEST_CASE("fb_prim_upper_bound (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_prim_upper_bound is unimplemented");
    }
    TEST_CASE("fb_random_forest_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_random_forest_fit is unimplemented");
    }
    TEST_CASE("fb_reduce_argmax_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_argmax_d is unimplemented");
    }
    TEST_CASE("fb_reduce_argmax_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_argmax_s is unimplemented");
    }
    TEST_CASE("fb_reduce_argmin_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_argmin_d is unimplemented");
    }
    TEST_CASE("fb_reduce_argmin_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_argmin_s is unimplemented");
    }
    TEST_CASE("fb_reduce_axis_max_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_axis_max_d is unimplemented");
    }
    TEST_CASE("fb_reduce_axis_max_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_axis_max_s is unimplemented");
    }
    TEST_CASE("fb_reduce_axis_min_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_axis_min_s is unimplemented");
    }
    TEST_CASE("fb_reduce_axis_sum_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_axis_sum_d is unimplemented");
    }
    TEST_CASE("fb_reduce_axis_sum_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_axis_sum_s is unimplemented");
    }
    TEST_CASE("fb_reduce_max_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_max_d is unimplemented");
    }
    TEST_CASE("fb_reduce_max_i32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_max_i32 is unimplemented");
    }
    TEST_CASE("fb_reduce_max_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_max_s is unimplemented");
    }
    TEST_CASE("fb_reduce_min_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_min_d is unimplemented");
    }
    TEST_CASE("fb_reduce_min_i32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_min_i32 is unimplemented");
    }
    TEST_CASE("fb_reduce_min_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_min_s is unimplemented");
    }
    TEST_CASE("fb_reduce_norm1_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_norm1_d is unimplemented");
    }
    TEST_CASE("fb_reduce_norm1_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_norm1_s is unimplemented");
    }
    TEST_CASE("fb_reduce_norm2_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_norm2_d is unimplemented");
    }
    TEST_CASE("fb_reduce_norm2_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_norm2_s is unimplemented");
    }
    TEST_CASE("fb_reduce_norminf_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_norminf_d is unimplemented");
    }
    TEST_CASE("fb_reduce_norminf_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_norminf_s is unimplemented");
    }
    TEST_CASE("fb_reduce_prod_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_prod_d is unimplemented");
    }
    TEST_CASE("fb_reduce_prod_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_prod_s is unimplemented");
    }
    TEST_CASE("fb_reduce_std_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_std_d is unimplemented");
    }
    TEST_CASE("fb_reduce_std_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_std_s is unimplemented");
    }
    TEST_CASE("fb_reduce_sum_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_sum_d is unimplemented");
    }
    TEST_CASE("fb_reduce_sum_i32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_sum_i32 is unimplemented");
    }
    TEST_CASE("fb_reduce_sum_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_sum_s is unimplemented");
    }
    TEST_CASE("fb_reduce_sum_u32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_sum_u32 is unimplemented");
    }
    TEST_CASE("fb_reduce_var_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_var_d is unimplemented");
    }
    TEST_CASE("fb_reduce_var_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduce_var_s is unimplemented");
    }
    TEST_CASE("fb_reduction_unified (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_reduction_unified is unimplemented");
    }
    TEST_CASE("fb_relu_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_relu_backward is unimplemented");
    }
    TEST_CASE("fb_relu_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_relu_forward is unimplemented");
    }
    TEST_CASE("fb_ridge_regression (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_ridge_regression is unimplemented");
    }
    TEST_CASE("fb_rng_c_bernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_bernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_c_beta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_beta is unimplemented");
    }
    TEST_CASE("fb_rng_c_binomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_binomial is unimplemented");
    }
    TEST_CASE("fb_rng_c_cauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_cauchy is unimplemented");
    }
    TEST_CASE("fb_rng_c_exponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_exponential is unimplemented");
    }
    TEST_CASE("fb_rng_c_gamma_dist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_gamma_dist is unimplemented");
    }
    TEST_CASE("fb_rng_c_gaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_gaussian is unimplemented");
    }
    TEST_CASE("fb_rng_c_lognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_lognormal is unimplemented");
    }
    TEST_CASE("fb_rng_c_poisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_poisson is unimplemented");
    }
    TEST_CASE("fb_rng_c_uniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_c_uniform is unimplemented");
    }
    TEST_CASE("fb_rng_cbernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cbernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_cbeta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cbeta is unimplemented");
    }
    TEST_CASE("fb_rng_cbinomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cbinomial is unimplemented");
    }
    TEST_CASE("fb_rng_ccauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_ccauchy is unimplemented");
    }
    TEST_CASE("fb_rng_cexponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cexponential is unimplemented");
    }
    TEST_CASE("fb_rng_cgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cgamma is unimplemented");
    }
    TEST_CASE("fb_rng_cgamma_dist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cgamma_dist is unimplemented");
    }
    TEST_CASE("fb_rng_cgaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cgaussian is unimplemented");
    }
    TEST_CASE("fb_rng_clognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_clognormal is unimplemented");
    }
    TEST_CASE("fb_rng_cpoisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cpoisson is unimplemented");
    }
    TEST_CASE("fb_rng_create (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_create is unimplemented");
    }
    TEST_CASE("fb_rng_create_mt19937 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_create_mt19937 is unimplemented");
    }
    TEST_CASE("fb_rng_create_pcg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_create_pcg is unimplemented");
    }
    TEST_CASE("fb_rng_cuniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_cuniform is unimplemented");
    }
    TEST_CASE("fb_rng_d_bernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_bernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_d_beta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_beta is unimplemented");
    }
    TEST_CASE("fb_rng_d_binomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_binomial is unimplemented");
    }
    TEST_CASE("fb_rng_d_cauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_cauchy is unimplemented");
    }
    TEST_CASE("fb_rng_d_exponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_exponential is unimplemented");
    }
    TEST_CASE("fb_rng_d_gamma_dist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_gamma_dist is unimplemented");
    }
    TEST_CASE("fb_rng_d_gaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_gaussian is unimplemented");
    }
    TEST_CASE("fb_rng_d_lognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_lognormal is unimplemented");
    }
    TEST_CASE("fb_rng_d_poisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_poisson is unimplemented");
    }
    TEST_CASE("fb_rng_d_uniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_d_uniform is unimplemented");
    }
    TEST_CASE("fb_rng_dbernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dbernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_dbeta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dbeta is unimplemented");
    }
    TEST_CASE("fb_rng_dbinomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dbinomial is unimplemented");
    }
    TEST_CASE("fb_rng_dcauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dcauchy is unimplemented");
    }
    TEST_CASE("fb_rng_dexponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dexponential is unimplemented");
    }
    TEST_CASE("fb_rng_dgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dgamma is unimplemented");
    }
    TEST_CASE("fb_rng_dgamma_dist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dgamma_dist is unimplemented");
    }
    TEST_CASE("fb_rng_dgaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dgaussian is unimplemented");
    }
    TEST_CASE("fb_rng_dlognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dlognormal is unimplemented");
    }
    TEST_CASE("fb_rng_dpoisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_dpoisson is unimplemented");
    }
    TEST_CASE("fb_rng_duniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_duniform is unimplemented");
    }
    TEST_CASE("fb_rng_next_double (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_next_double is unimplemented");
    }
    TEST_CASE("fb_rng_next_float (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_next_float is unimplemented");
    }
    TEST_CASE("fb_rng_philox_next4 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_philox_next4 is unimplemented");
    }
    TEST_CASE("fb_rng_s_bernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_bernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_s_beta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_beta is unimplemented");
    }
    TEST_CASE("fb_rng_s_binomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_binomial is unimplemented");
    }
    TEST_CASE("fb_rng_s_cauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_cauchy is unimplemented");
    }
    TEST_CASE("fb_rng_s_exponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_exponential is unimplemented");
    }
    TEST_CASE("fb_rng_s_gamma_dist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_gamma_dist is unimplemented");
    }
    TEST_CASE("fb_rng_s_gaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_gaussian is unimplemented");
    }
    TEST_CASE("fb_rng_s_lognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_lognormal is unimplemented");
    }
    TEST_CASE("fb_rng_s_poisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_poisson is unimplemented");
    }
    TEST_CASE("fb_rng_s_uniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_s_uniform is unimplemented");
    }
    TEST_CASE("fb_rng_sbernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_sbernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_sbeta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_sbeta is unimplemented");
    }
    TEST_CASE("fb_rng_sbinomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_sbinomial is unimplemented");
    }
    TEST_CASE("fb_rng_scauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_scauchy is unimplemented");
    }
    TEST_CASE("fb_rng_sexponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_sexponential is unimplemented");
    }
    TEST_CASE("fb_rng_sgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_sgamma is unimplemented");
    }
    TEST_CASE("fb_rng_sgamma_dist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_sgamma_dist is unimplemented");
    }
    TEST_CASE("fb_rng_sgaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_sgaussian is unimplemented");
    }
    TEST_CASE("fb_rng_slognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_slognormal is unimplemented");
    }
    TEST_CASE("fb_rng_spoisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_spoisson is unimplemented");
    }
    TEST_CASE("fb_rng_suniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_suniform is unimplemented");
    }
    TEST_CASE("fb_rng_z_bernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_bernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_z_beta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_beta is unimplemented");
    }
    TEST_CASE("fb_rng_z_binomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_binomial is unimplemented");
    }
    TEST_CASE("fb_rng_z_cauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_cauchy is unimplemented");
    }
    TEST_CASE("fb_rng_z_exponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_exponential is unimplemented");
    }
    TEST_CASE("fb_rng_z_gamma_dist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_gamma_dist is unimplemented");
    }
    TEST_CASE("fb_rng_z_gaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_gaussian is unimplemented");
    }
    TEST_CASE("fb_rng_z_lognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_lognormal is unimplemented");
    }
    TEST_CASE("fb_rng_z_poisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_poisson is unimplemented");
    }
    TEST_CASE("fb_rng_z_uniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_z_uniform is unimplemented");
    }
    TEST_CASE("fb_rng_zbernoulli (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zbernoulli is unimplemented");
    }
    TEST_CASE("fb_rng_zbeta (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zbeta is unimplemented");
    }
    TEST_CASE("fb_rng_zbinomial (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zbinomial is unimplemented");
    }
    TEST_CASE("fb_rng_zcauchy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zcauchy is unimplemented");
    }
    TEST_CASE("fb_rng_zexponential (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zexponential is unimplemented");
    }
    TEST_CASE("fb_rng_zgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zgamma is unimplemented");
    }
    TEST_CASE("fb_rng_zgamma_dist (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zgamma_dist is unimplemented");
    }
    TEST_CASE("fb_rng_zgaussian (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zgaussian is unimplemented");
    }
    TEST_CASE("fb_rng_zlognormal (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zlognormal is unimplemented");
    }
    TEST_CASE("fb_rng_zpoisson (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zpoisson is unimplemented");
    }
    TEST_CASE("fb_rng_zuniform (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rng_zuniform is unimplemented");
    }
    TEST_CASE("fb_rnn_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rnn_forward is unimplemented");
    }
    TEST_CASE("fb_rocwmma_fill_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_fill_bf16 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_fill_f16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_fill_f16 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_fill_f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_fill_f32 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_fill_f64 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_fill_f64 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_load_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_load_bf16 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_load_f16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_load_f16 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_load_f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_load_f32 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_load_f64 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_load_f64 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_mma_sync_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_mma_sync_bf16 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_mma_sync_f16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_mma_sync_f16 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_mma_sync_f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_mma_sync_f32 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_mma_sync_f64 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_mma_sync_f64 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_store_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_store_bf16 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_store_f16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_store_f16 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_store_f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_store_f32 is unimplemented");
    }
    TEST_CASE("fb_rocwmma_store_f64 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_rocwmma_store_f64 is unimplemented");
    }
    TEST_CASE("fb_scaled_dot_product_attention (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scaled_dot_product_attention is unimplemented");
    }
    TEST_CASE("fb_scan_max_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_max_d is unimplemented");
    }
    TEST_CASE("fb_scan_max_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_max_s is unimplemented");
    }
    TEST_CASE("fb_scan_min_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_min_d is unimplemented");
    }
    TEST_CASE("fb_scan_min_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_min_s is unimplemented");
    }
    TEST_CASE("fb_scan_prod_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_prod_d is unimplemented");
    }
    TEST_CASE("fb_scan_prod_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_prod_s is unimplemented");
    }
    TEST_CASE("fb_scan_segmented_sum_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_segmented_sum_d is unimplemented");
    }
    TEST_CASE("fb_scan_segmented_sum_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_segmented_sum_s is unimplemented");
    }
    TEST_CASE("fb_scan_sum_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_sum_d is unimplemented");
    }
    TEST_CASE("fb_scan_sum_i32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_sum_i32 is unimplemented");
    }
    TEST_CASE("fb_scan_sum_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_sum_s is unimplemented");
    }
    TEST_CASE("fb_scan_sum_u32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scan_sum_u32 is unimplemented");
    }
    TEST_CASE("fb_scatter_add_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scatter_add_d is unimplemented");
    }
    TEST_CASE("fb_scatter_add_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scatter_add_s is unimplemented");
    }
    TEST_CASE("fb_scatter_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scatter_d is unimplemented");
    }
    TEST_CASE("fb_scatter_i32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scatter_i32 is unimplemented");
    }
    TEST_CASE("fb_scatter_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_scatter_s is unimplemented");
    }
    TEST_CASE("fb_sgd_linear_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sgd_linear_fit is unimplemented");
    }
    TEST_CASE("fb_sigmoid_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sigmoid_backward is unimplemented");
    }
    TEST_CASE("fb_sigmoid_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sigmoid_forward is unimplemented");
    }
    TEST_CASE("fb_silhouette_score (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_silhouette_score is unimplemented");
    }
    TEST_CASE("fb_softmax_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_softmax_forward is unimplemented");
    }
    TEST_CASE("fb_softplus_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_softplus_backward is unimplemented");
    }
    TEST_CASE("fb_softplus_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_softplus_forward is unimplemented");
    }
    TEST_CASE("fb_sort_by_key_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sort_by_key_d is unimplemented");
    }
    TEST_CASE("fb_sort_by_key_i32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sort_by_key_i32 is unimplemented");
    }
    TEST_CASE("fb_sort_by_key_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sort_by_key_s is unimplemented");
    }
    TEST_CASE("fb_sort_by_key_u32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sort_by_key_u32 is unimplemented");
    }
    TEST_CASE("fb_sort_u32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sort_u32 is unimplemented");
    }
    TEST_CASE("fb_sort_u64 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sort_u64 is unimplemented");
    }
    TEST_CASE("fb_sparse_add_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_add_c is unimplemented");
    }
    TEST_CASE("fb_sparse_add_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_add_d is unimplemented");
    }
    TEST_CASE("fb_sparse_add_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_add_s is unimplemented");
    }
    TEST_CASE("fb_sparse_add_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_add_z is unimplemented");
    }
    TEST_CASE("fb_sparse_bicg_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicg_c is unimplemented");
    }
    TEST_CASE("fb_sparse_bicg_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicg_d is unimplemented");
    }
    TEST_CASE("fb_sparse_bicg_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicg_s is unimplemented");
    }
    TEST_CASE("fb_sparse_bicg_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicg_z is unimplemented");
    }
    TEST_CASE("fb_sparse_bicgstab_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicgstab_c is unimplemented");
    }
    TEST_CASE("fb_sparse_bicgstab_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicgstab_d is unimplemented");
    }
    TEST_CASE("fb_sparse_bicgstab_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicgstab_s is unimplemented");
    }
    TEST_CASE("fb_sparse_bicgstab_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_bicgstab_z is unimplemented");
    }
    TEST_CASE("fb_sparse_c_create_bsr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_create_bsr is unimplemented");
    }
    TEST_CASE("fb_sparse_c_create_coo (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_create_coo is unimplemented");
    }
    TEST_CASE("fb_sparse_c_create_csc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_create_csc is unimplemented");
    }
    TEST_CASE("fb_sparse_c_create_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_create_csr is unimplemented");
    }
    TEST_CASE("fb_sparse_c_hermm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_hermm is unimplemented");
    }
    TEST_CASE("fb_sparse_c_hermv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_hermv is unimplemented");
    }
    TEST_CASE("fb_sparse_c_mm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_mm is unimplemented");
    }
    TEST_CASE("fb_sparse_c_mv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_mv is unimplemented");
    }
    TEST_CASE("fb_sparse_c_sv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_sv is unimplemented");
    }
    TEST_CASE("fb_sparse_c_symm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_symm is unimplemented");
    }
    TEST_CASE("fb_sparse_c_symv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_symv is unimplemented");
    }
    TEST_CASE("fb_sparse_c_syr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_syr2k is unimplemented");
    }
    TEST_CASE("fb_sparse_c_syrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_syrk is unimplemented");
    }
    TEST_CASE("fb_sparse_c_trsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_trsm is unimplemented");
    }
    TEST_CASE("fb_sparse_c_trsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_c_trsv is unimplemented");
    }
    TEST_CASE("fb_sparse_cg_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_cg_c is unimplemented");
    }
    TEST_CASE("fb_sparse_cg_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_cg_d is unimplemented");
    }
    TEST_CASE("fb_sparse_cg_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_cg_s is unimplemented");
    }
    TEST_CASE("fb_sparse_cg_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_cg_z is unimplemented");
    }
    TEST_CASE("fb_sparse_coo_to_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_coo_to_csr is unimplemented");
    }
    TEST_CASE("fb_sparse_csr_to_coo (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_csr_to_coo is unimplemented");
    }
    TEST_CASE("fb_sparse_d_create_bsr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_create_bsr is unimplemented");
    }
    TEST_CASE("fb_sparse_d_create_coo (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_create_coo is unimplemented");
    }
    TEST_CASE("fb_sparse_d_create_csc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_create_csc is unimplemented");
    }
    TEST_CASE("fb_sparse_d_create_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_create_csr is unimplemented");
    }
    TEST_CASE("fb_sparse_d_mm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_mm is unimplemented");
    }
    TEST_CASE("fb_sparse_d_mv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_mv is unimplemented");
    }
    TEST_CASE("fb_sparse_d_sm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_sm is unimplemented");
    }
    TEST_CASE("fb_sparse_d_sv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_sv is unimplemented");
    }
    TEST_CASE("fb_sparse_d_symm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_symm is unimplemented");
    }
    TEST_CASE("fb_sparse_d_symv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_symv is unimplemented");
    }
    TEST_CASE("fb_sparse_d_syr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_syr2k is unimplemented");
    }
    TEST_CASE("fb_sparse_d_syrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_syrk is unimplemented");
    }
    TEST_CASE("fb_sparse_d_trsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_trsm is unimplemented");
    }
    TEST_CASE("fb_sparse_d_trsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_d_trsv is unimplemented");
    }
    TEST_CASE("fb_sparse_export_csr_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_export_csr_d is unimplemented");
    }
    TEST_CASE("fb_sparse_export_csr_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_export_csr_s is unimplemented");
    }
    TEST_CASE("fb_sparse_fgmres_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_fgmres_c is unimplemented");
    }
    TEST_CASE("fb_sparse_fgmres_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_fgmres_d is unimplemented");
    }
    TEST_CASE("fb_sparse_fgmres_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_fgmres_s is unimplemented");
    }
    TEST_CASE("fb_sparse_fgmres_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_fgmres_z is unimplemented");
    }
    TEST_CASE("fb_sparse_gmres_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_gmres_c is unimplemented");
    }
    TEST_CASE("fb_sparse_gmres_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_gmres_d is unimplemented");
    }
    TEST_CASE("fb_sparse_gmres_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_gmres_s is unimplemented");
    }
    TEST_CASE("fb_sparse_gmres_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_gmres_z is unimplemented");
    }
    TEST_CASE("fb_sparse_minres_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_minres_c is unimplemented");
    }
    TEST_CASE("fb_sparse_minres_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_minres_d is unimplemented");
    }
    TEST_CASE("fb_sparse_minres_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_minres_s is unimplemented");
    }
    TEST_CASE("fb_sparse_minres_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_minres_z is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_apply_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_apply_c is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_apply_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_apply_d is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_apply_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_apply_s is unimplemented");
    }
    TEST_CASE("fb_sparse_precond_apply_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_precond_apply_z is unimplemented");
    }
    TEST_CASE("fb_sparse_prune_to_2_4_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_prune_to_2_4_d is unimplemented");
    }
    TEST_CASE("fb_sparse_prune_to_2_4_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_prune_to_2_4_s is unimplemented");
    }
    TEST_CASE("fb_sparse_qmr_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_qmr_c is unimplemented");
    }
    TEST_CASE("fb_sparse_qmr_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_qmr_d is unimplemented");
    }
    TEST_CASE("fb_sparse_qmr_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_qmr_s is unimplemented");
    }
    TEST_CASE("fb_sparse_qmr_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_qmr_z is unimplemented");
    }
    TEST_CASE("fb_sparse_s_create_bsr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_create_bsr is unimplemented");
    }
    TEST_CASE("fb_sparse_s_create_coo (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_create_coo is unimplemented");
    }
    TEST_CASE("fb_sparse_s_create_csc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_create_csc is unimplemented");
    }
    TEST_CASE("fb_sparse_s_create_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_create_csr is unimplemented");
    }
    TEST_CASE("fb_sparse_s_mm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_mm is unimplemented");
    }
    TEST_CASE("fb_sparse_s_mv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_mv is unimplemented");
    }
    TEST_CASE("fb_sparse_s_sm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_sm is unimplemented");
    }
    TEST_CASE("fb_sparse_s_sv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_sv is unimplemented");
    }
    TEST_CASE("fb_sparse_s_symm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_symm is unimplemented");
    }
    TEST_CASE("fb_sparse_s_symv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_symv is unimplemented");
    }
    TEST_CASE("fb_sparse_s_syr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_syr2k is unimplemented");
    }
    TEST_CASE("fb_sparse_s_syrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_syrk is unimplemented");
    }
    TEST_CASE("fb_sparse_s_trsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_trsm is unimplemented");
    }
    TEST_CASE("fb_sparse_s_trsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_s_trsv is unimplemented");
    }
    TEST_CASE("fb_sparse_tfqmr_c (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_tfqmr_c is unimplemented");
    }
    TEST_CASE("fb_sparse_tfqmr_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_tfqmr_d is unimplemented");
    }
    TEST_CASE("fb_sparse_tfqmr_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_tfqmr_s is unimplemented");
    }
    TEST_CASE("fb_sparse_tfqmr_z (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_tfqmr_z is unimplemented");
    }
    TEST_CASE("fb_sparse_z_create_bsr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_create_bsr is unimplemented");
    }
    TEST_CASE("fb_sparse_z_create_coo (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_create_coo is unimplemented");
    }
    TEST_CASE("fb_sparse_z_create_csc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_create_csc is unimplemented");
    }
    TEST_CASE("fb_sparse_z_create_csr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_create_csr is unimplemented");
    }
    TEST_CASE("fb_sparse_z_hermm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_hermm is unimplemented");
    }
    TEST_CASE("fb_sparse_z_hermv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_hermv is unimplemented");
    }
    TEST_CASE("fb_sparse_z_mm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_mm is unimplemented");
    }
    TEST_CASE("fb_sparse_z_mv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_mv is unimplemented");
    }
    TEST_CASE("fb_sparse_z_sv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_sv is unimplemented");
    }
    TEST_CASE("fb_sparse_z_symm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_symm is unimplemented");
    }
    TEST_CASE("fb_sparse_z_symv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_symv is unimplemented");
    }
    TEST_CASE("fb_sparse_z_syr2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_syr2k is unimplemented");
    }
    TEST_CASE("fb_sparse_z_syrk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_syrk is unimplemented");
    }
    TEST_CASE("fb_sparse_z_trsm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_trsm is unimplemented");
    }
    TEST_CASE("fb_sparse_z_trsv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_sparse_z_trsv is unimplemented");
    }
    TEST_CASE("fb_spectral_clustering_fit (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spectral_clustering_fit is unimplemented");
    }
    TEST_CASE("fb_spline_eval_kth_derivative (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval_kth_derivative is unimplemented");
    }
    TEST_CASE("fb_spline_eval_parametric (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_eval_parametric is unimplemented");
    }
    TEST_CASE("fb_spline_find_roots (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_find_roots is unimplemented");
    }
    TEST_CASE("fb_spline_min_max (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_spline_min_max is unimplemented");
    }
    TEST_CASE("fb_stats_iqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_iqr is unimplemented");
    }
    TEST_CASE("fb_stats_moments (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_stats_moments is unimplemented");
    }
    TEST_CASE("fb_swish_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_swish_backward is unimplemented");
    }
    TEST_CASE("fb_swish_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_swish_forward is unimplemented");
    }
    TEST_CASE("fb_tanh_backward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tanh_backward is unimplemented");
    }
    TEST_CASE("fb_tanh_forward (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tanh_forward is unimplemented");
    }
    TEST_CASE("fb_tensor_add_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_add_d is unimplemented");
    }
    TEST_CASE("fb_tensor_contract_batched_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_contract_batched_d is unimplemented");
    }
    TEST_CASE("fb_tensor_contract_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_contract_d is unimplemented");
    }
    TEST_CASE("fb_tensor_copy_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_copy_d is unimplemented");
    }
    TEST_CASE("fb_tensor_cp_decomp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_cp_decomp is unimplemented");
    }
    TEST_CASE("fb_tensor_cp_decomp_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_cp_decomp_d is unimplemented");
    }
    TEST_CASE("fb_tensor_gemm_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_gemm_d is unimplemented");
    }
    TEST_CASE("fb_tensor_hadamard_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_hadamard_d is unimplemented");
    }
    TEST_CASE("fb_tensor_permute_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_permute_d is unimplemented");
    }
    TEST_CASE("fb_tensor_reduce_sum_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_reduce_sum_d is unimplemented");
    }
    TEST_CASE("fb_tensor_scale_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_scale_d is unimplemented");
    }
    TEST_CASE("fb_tensor_transpose_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_transpose_d is unimplemented");
    }
    TEST_CASE("fb_tensor_transpose_scale_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_transpose_scale_d is unimplemented");
    }
    TEST_CASE("fb_tensor_ttm_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_ttm_d is unimplemented");
    }
    TEST_CASE("fb_tensor_ttv_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_ttv_d is unimplemented");
    }
    TEST_CASE("fb_tensor_tucker_decomp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_tucker_decomp is unimplemented");
    }
    TEST_CASE("fb_tensor_tucker_decomp_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_tensor_tucker_decomp_d is unimplemented");
    }
    TEST_CASE("fb_topk_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_topk_d is unimplemented");
    }
    TEST_CASE("fb_topk_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_topk_s is unimplemented");
    }
    TEST_CASE("fb_transform2_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_transform2_d is unimplemented");
    }
    TEST_CASE("fb_transform2_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_transform2_s is unimplemented");
    }
    TEST_CASE("fb_transform_d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_transform_d is unimplemented");
    }
    TEST_CASE("fb_transform_s (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_transform_s is unimplemented");
    }
    TEST_CASE("fb_unique_i32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_unique_i32 is unimplemented");
    }
    TEST_CASE("fb_unique_u32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_unique_u32 is unimplemented");
    }
    TEST_CASE("fb_vcacos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcacos is unimplemented");
    }
    TEST_CASE("fb_vcacosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcacosh is unimplemented");
    }
    TEST_CASE("fb_vcasin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcasin is unimplemented");
    }
    TEST_CASE("fb_vcasinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcasinh is unimplemented");
    }
    TEST_CASE("fb_vcatan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcatan is unimplemented");
    }
    TEST_CASE("fb_vcatanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcatanh is unimplemented");
    }
    TEST_CASE("fb_vccbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vccbrt is unimplemented");
    }
    TEST_CASE("fb_vccos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vccos is unimplemented");
    }
    TEST_CASE("fb_vccosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vccosh is unimplemented");
    }
    TEST_CASE("fb_vcerf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcerf is unimplemented");
    }
    TEST_CASE("fb_vcerfc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcerfc is unimplemented");
    }
    TEST_CASE("fb_vcerfinv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcerfinv is unimplemented");
    }
    TEST_CASE("fb_vcexp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcexp is unimplemented");
    }
    TEST_CASE("fb_vcexp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcexp2 is unimplemented");
    }
    TEST_CASE("fb_vcgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcgamma is unimplemented");
    }
    TEST_CASE("fb_vcinvcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcinvcbrt is unimplemented");
    }
    TEST_CASE("fb_vcinvsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcinvsqrt is unimplemented");
    }
    TEST_CASE("fb_vcj0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcj0 is unimplemented");
    }
    TEST_CASE("fb_vcj1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcj1 is unimplemented");
    }
    TEST_CASE("fb_vclgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vclgamma is unimplemented");
    }
    TEST_CASE("fb_vclog (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vclog is unimplemented");
    }
    TEST_CASE("fb_vclog10 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vclog10 is unimplemented");
    }
    TEST_CASE("fb_vclog2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vclog2 is unimplemented");
    }
    TEST_CASE("fb_vcpow (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcpow is unimplemented");
    }
    TEST_CASE("fb_vcpow2o3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcpow2o3 is unimplemented");
    }
    TEST_CASE("fb_vcpow3o2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcpow3o2 is unimplemented");
    }
    TEST_CASE("fb_vcsin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcsin is unimplemented");
    }
    TEST_CASE("fb_vcsinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcsinh is unimplemented");
    }
    TEST_CASE("fb_vcsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vcsqrt is unimplemented");
    }
    TEST_CASE("fb_vctan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vctan is unimplemented");
    }
    TEST_CASE("fb_vctanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vctanh is unimplemented");
    }
    TEST_CASE("fb_vdacos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdacos is unimplemented");
    }
    TEST_CASE("fb_vdacosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdacosh is unimplemented");
    }
    TEST_CASE("fb_vdasin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdasin is unimplemented");
    }
    TEST_CASE("fb_vdasinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdasinh is unimplemented");
    }
    TEST_CASE("fb_vdatan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdatan is unimplemented");
    }
    TEST_CASE("fb_vdatanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdatanh is unimplemented");
    }
    TEST_CASE("fb_vdcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdcbrt is unimplemented");
    }
    TEST_CASE("fb_vdcos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdcos is unimplemented");
    }
    TEST_CASE("fb_vdcosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdcosh is unimplemented");
    }
    TEST_CASE("fb_vderf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vderf is unimplemented");
    }
    TEST_CASE("fb_vderfc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vderfc is unimplemented");
    }
    TEST_CASE("fb_vderfinv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vderfinv is unimplemented");
    }
    TEST_CASE("fb_vdexp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdexp is unimplemented");
    }
    TEST_CASE("fb_vdexp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdexp2 is unimplemented");
    }
    TEST_CASE("fb_vdgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdgamma is unimplemented");
    }
    TEST_CASE("fb_vdinvcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdinvcbrt is unimplemented");
    }
    TEST_CASE("fb_vdinvsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdinvsqrt is unimplemented");
    }
    TEST_CASE("fb_vdj0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdj0 is unimplemented");
    }
    TEST_CASE("fb_vdj1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdj1 is unimplemented");
    }
    TEST_CASE("fb_vdlgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdlgamma is unimplemented");
    }
    TEST_CASE("fb_vdlog (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdlog is unimplemented");
    }
    TEST_CASE("fb_vdlog10 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdlog10 is unimplemented");
    }
    TEST_CASE("fb_vdlog2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdlog2 is unimplemented");
    }
    TEST_CASE("fb_vdpow (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdpow is unimplemented");
    }
    TEST_CASE("fb_vdpow2o3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdpow2o3 is unimplemented");
    }
    TEST_CASE("fb_vdpow3o2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdpow3o2 is unimplemented");
    }
    TEST_CASE("fb_vdsin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdsin is unimplemented");
    }
    TEST_CASE("fb_vdsinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdsinh is unimplemented");
    }
    TEST_CASE("fb_vdsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdsqrt is unimplemented");
    }
    TEST_CASE("fb_vdtan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdtan is unimplemented");
    }
    TEST_CASE("fb_vdtanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdtanh is unimplemented");
    }
    TEST_CASE("fb_vdy0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdy0 is unimplemented");
    }
    TEST_CASE("fb_vdy1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vdy1 is unimplemented");
    }
    TEST_CASE("fb_vsacos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsacos is unimplemented");
    }
    TEST_CASE("fb_vsacosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsacosh is unimplemented");
    }
    TEST_CASE("fb_vsasin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsasin is unimplemented");
    }
    TEST_CASE("fb_vsasinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsasinh is unimplemented");
    }
    TEST_CASE("fb_vsatan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsatan is unimplemented");
    }
    TEST_CASE("fb_vsatanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsatanh is unimplemented");
    }
    TEST_CASE("fb_vscbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vscbrt is unimplemented");
    }
    TEST_CASE("fb_vscos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vscos is unimplemented");
    }
    TEST_CASE("fb_vscosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vscosh is unimplemented");
    }
    TEST_CASE("fb_vserf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vserf is unimplemented");
    }
    TEST_CASE("fb_vserfc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vserfc is unimplemented");
    }
    TEST_CASE("fb_vserfinv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vserfinv is unimplemented");
    }
    TEST_CASE("fb_vsexp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsexp is unimplemented");
    }
    TEST_CASE("fb_vsexp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsexp2 is unimplemented");
    }
    TEST_CASE("fb_vsgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsgamma is unimplemented");
    }
    TEST_CASE("fb_vsinvcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsinvcbrt is unimplemented");
    }
    TEST_CASE("fb_vsinvsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsinvsqrt is unimplemented");
    }
    TEST_CASE("fb_vsj0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsj0 is unimplemented");
    }
    TEST_CASE("fb_vsj1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsj1 is unimplemented");
    }
    TEST_CASE("fb_vslgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vslgamma is unimplemented");
    }
    TEST_CASE("fb_vslog (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vslog is unimplemented");
    }
    TEST_CASE("fb_vslog10 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vslog10 is unimplemented");
    }
    TEST_CASE("fb_vslog2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vslog2 is unimplemented");
    }
    TEST_CASE("fb_vspow (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vspow is unimplemented");
    }
    TEST_CASE("fb_vspow2o3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vspow2o3 is unimplemented");
    }
    TEST_CASE("fb_vspow3o2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vspow3o2 is unimplemented");
    }
    TEST_CASE("fb_vssin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vssin is unimplemented");
    }
    TEST_CASE("fb_vssinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vssinh is unimplemented");
    }
    TEST_CASE("fb_vssqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vssqrt is unimplemented");
    }
    TEST_CASE("fb_vstan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vstan is unimplemented");
    }
    TEST_CASE("fb_vstanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vstanh is unimplemented");
    }
    TEST_CASE("fb_vsy0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsy0 is unimplemented");
    }
    TEST_CASE("fb_vsy1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vsy1 is unimplemented");
    }
    TEST_CASE("fb_vzacos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzacos is unimplemented");
    }
    TEST_CASE("fb_vzacosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzacosh is unimplemented");
    }
    TEST_CASE("fb_vzasin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzasin is unimplemented");
    }
    TEST_CASE("fb_vzasinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzasinh is unimplemented");
    }
    TEST_CASE("fb_vzatan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzatan is unimplemented");
    }
    TEST_CASE("fb_vzatanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzatanh is unimplemented");
    }
    TEST_CASE("fb_vzcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzcbrt is unimplemented");
    }
    TEST_CASE("fb_vzcos (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzcos is unimplemented");
    }
    TEST_CASE("fb_vzcosh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzcosh is unimplemented");
    }
    TEST_CASE("fb_vzerf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzerf is unimplemented");
    }
    TEST_CASE("fb_vzerfc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzerfc is unimplemented");
    }
    TEST_CASE("fb_vzerfinv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzerfinv is unimplemented");
    }
    TEST_CASE("fb_vzexp (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzexp is unimplemented");
    }
    TEST_CASE("fb_vzexp2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzexp2 is unimplemented");
    }
    TEST_CASE("fb_vzgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzgamma is unimplemented");
    }
    TEST_CASE("fb_vzinvcbrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzinvcbrt is unimplemented");
    }
    TEST_CASE("fb_vzinvsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzinvsqrt is unimplemented");
    }
    TEST_CASE("fb_vzj0 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzj0 is unimplemented");
    }
    TEST_CASE("fb_vzj1 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzj1 is unimplemented");
    }
    TEST_CASE("fb_vzlgamma (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzlgamma is unimplemented");
    }
    TEST_CASE("fb_vzlog (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzlog is unimplemented");
    }
    TEST_CASE("fb_vzlog10 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzlog10 is unimplemented");
    }
    TEST_CASE("fb_vzlog2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzlog2 is unimplemented");
    }
    TEST_CASE("fb_vzpow (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzpow is unimplemented");
    }
    TEST_CASE("fb_vzpow2o3 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzpow2o3 is unimplemented");
    }
    TEST_CASE("fb_vzpow3o2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzpow3o2 is unimplemented");
    }
    TEST_CASE("fb_vzsin (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzsin is unimplemented");
    }
    TEST_CASE("fb_vzsinh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzsinh is unimplemented");
    }
    TEST_CASE("fb_vzsqrt (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vzsqrt is unimplemented");
    }
    TEST_CASE("fb_vztan (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vztan is unimplemented");
    }
    TEST_CASE("fb_vztanh (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_vztanh is unimplemented");
    }
    TEST_CASE("fb_wmma_fill_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_fill_bf16 is unimplemented");
    }
    TEST_CASE("fb_wmma_fill_f16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_fill_f16 is unimplemented");
    }
    TEST_CASE("fb_wmma_fill_f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_fill_f32 is unimplemented");
    }
    TEST_CASE("fb_wmma_fill_f64 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_fill_f64 is unimplemented");
    }
    TEST_CASE("fb_wmma_load_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_load_bf16 is unimplemented");
    }
    TEST_CASE("fb_wmma_load_f16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_load_f16 is unimplemented");
    }
    TEST_CASE("fb_wmma_load_f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_load_f32 is unimplemented");
    }
    TEST_CASE("fb_wmma_load_f64 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_load_f64 is unimplemented");
    }
    TEST_CASE("fb_wmma_mma_sync_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_mma_sync_bf16 is unimplemented");
    }
    TEST_CASE("fb_wmma_mma_sync_f16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_mma_sync_f16 is unimplemented");
    }
    TEST_CASE("fb_wmma_mma_sync_f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_mma_sync_f32 is unimplemented");
    }
    TEST_CASE("fb_wmma_mma_sync_f64 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_mma_sync_f64 is unimplemented");
    }
    TEST_CASE("fb_wmma_store_bf16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_store_bf16 is unimplemented");
    }
    TEST_CASE("fb_wmma_store_f16 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_store_f16 is unimplemented");
    }
    TEST_CASE("fb_wmma_store_f32 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_store_f32 is unimplemented");
    }
    TEST_CASE("fb_wmma_store_f64 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "fb_wmma_store_f64 is unimplemented");
    }
    TEST_CASE("pcdotc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcdotc is unimplemented");
    }
    TEST_CASE("pcdotu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcdotu is unimplemented");
    }
    TEST_CASE("pcgeev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgeev is unimplemented");
    }
    TEST_CASE("pcgeqrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgeqrf is unimplemented");
    }
    TEST_CASE("pcgerc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgerc is unimplemented");
    }
    TEST_CASE("pcgeru (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcgeru is unimplemented");
    }
    TEST_CASE("pcggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcggev is unimplemented");
    }
    TEST_CASE("pcggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcggevx is unimplemented");
    }
    TEST_CASE("pchegvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchegvd is unimplemented");
    }
    TEST_CASE("pchegvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchegvx is unimplemented");
    }
    TEST_CASE("pchemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchemm is unimplemented");
    }
    TEST_CASE("pchemv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchemv is unimplemented");
    }
    TEST_CASE("pcher (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcher is unimplemented");
    }
    TEST_CASE("pcher2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcher2 is unimplemented");
    }
    TEST_CASE("pcher2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcher2k is unimplemented");
    }
    TEST_CASE("pcherk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcherk is unimplemented");
    }
    TEST_CASE("pchseqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pchseqr is unimplemented");
    }
    TEST_CASE("pciamax (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pciamax is unimplemented");
    }
    TEST_CASE("pclacpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclacpy is unimplemented");
    }
    TEST_CASE("pclangb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclangb is unimplemented");
    }
    TEST_CASE("pclange (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclange is unimplemented");
    }
    TEST_CASE("pclanhb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclanhb is unimplemented");
    }
    TEST_CASE("pclanhe (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclanhe is unimplemented");
    }
    TEST_CASE("pclanhs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclanhs is unimplemented");
    }
    TEST_CASE("pclansy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclansy is unimplemented");
    }
    TEST_CASE("pclantb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclantb is unimplemented");
    }
    TEST_CASE("pclantr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclantr is unimplemented");
    }
    TEST_CASE("pclap2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclap2d is unimplemented");
    }
    TEST_CASE("pclap2e (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclap2e is unimplemented");
    }
    TEST_CASE("pclapiv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclapiv is unimplemented");
    }
    TEST_CASE("pclarf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclarf is unimplemented");
    }
    TEST_CASE("pclarfb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclarfb is unimplemented");
    }
    TEST_CASE("pclarfg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclarfg is unimplemented");
    }
    TEST_CASE("pclarft (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclarft is unimplemented");
    }
    TEST_CASE("pclartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclartg is unimplemented");
    }
    TEST_CASE("pclascl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclascl is unimplemented");
    }
    TEST_CASE("pclaset (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclaset is unimplemented");
    }
    TEST_CASE("pclauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pclauum is unimplemented");
    }
    TEST_CASE("pcunglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcunglq is unimplemented");
    }
    TEST_CASE("pcungql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcungql is unimplemented");
    }
    TEST_CASE("pcungrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcungrq is unimplemented");
    }
    TEST_CASE("pcunmlq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcunmlq is unimplemented");
    }
    TEST_CASE("pcunmql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcunmql is unimplemented");
    }
    TEST_CASE("pcunmrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pcunmrq is unimplemented");
    }
    TEST_CASE("pdgeev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgeev is unimplemented");
    }
    TEST_CASE("pdgeqrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdgeqrf is unimplemented");
    }
    TEST_CASE("pdggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdggev is unimplemented");
    }
    TEST_CASE("pdggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdggevx is unimplemented");
    }
    TEST_CASE("pdhseqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdhseqr is unimplemented");
    }
    TEST_CASE("pdiamax (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdiamax is unimplemented");
    }
    TEST_CASE("pdlacpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlacpy is unimplemented");
    }
    TEST_CASE("pdlangb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlangb is unimplemented");
    }
    TEST_CASE("pdlange (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlange is unimplemented");
    }
    TEST_CASE("pdlanhs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlanhs is unimplemented");
    }
    TEST_CASE("pdlansy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlansy is unimplemented");
    }
    TEST_CASE("pdlantb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlantb is unimplemented");
    }
    TEST_CASE("pdlantr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlantr is unimplemented");
    }
    TEST_CASE("pdlap2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlap2d is unimplemented");
    }
    TEST_CASE("pdlap2e (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlap2e is unimplemented");
    }
    TEST_CASE("pdlapiv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlapiv is unimplemented");
    }
    TEST_CASE("pdlarf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlarf is unimplemented");
    }
    TEST_CASE("pdlarfb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlarfb is unimplemented");
    }
    TEST_CASE("pdlarfg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlarfg is unimplemented");
    }
    TEST_CASE("pdlarft (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlarft is unimplemented");
    }
    TEST_CASE("pdlartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlartg is unimplemented");
    }
    TEST_CASE("pdlascl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlascl is unimplemented");
    }
    TEST_CASE("pdlaset (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlaset is unimplemented");
    }
    TEST_CASE("pdlauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdlauum is unimplemented");
    }
    TEST_CASE("pdorglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdorglq is unimplemented");
    }
    TEST_CASE("pdorgql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdorgql is unimplemented");
    }
    TEST_CASE("pdorgrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdorgrq is unimplemented");
    }
    TEST_CASE("pdormlq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdormlq is unimplemented");
    }
    TEST_CASE("pdormql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdormql is unimplemented");
    }
    TEST_CASE("pdormrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdormrq is unimplemented");
    }
    TEST_CASE("pdrot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdrot is unimplemented");
    }
    TEST_CASE("pdsygvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsygvd is unimplemented");
    }
    TEST_CASE("pdsygvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pdsygvx is unimplemented");
    }
    TEST_CASE("psgeev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgeev is unimplemented");
    }
    TEST_CASE("psgeqrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psgeqrf is unimplemented");
    }
    TEST_CASE("psggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psggev is unimplemented");
    }
    TEST_CASE("psggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psggevx is unimplemented");
    }
    TEST_CASE("pshseqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pshseqr is unimplemented");
    }
    TEST_CASE("psiamax (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psiamax is unimplemented");
    }
    TEST_CASE("pslacpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslacpy is unimplemented");
    }
    TEST_CASE("pslangb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslangb is unimplemented");
    }
    TEST_CASE("pslange (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslange is unimplemented");
    }
    TEST_CASE("pslanhs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslanhs is unimplemented");
    }
    TEST_CASE("pslansy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslansy is unimplemented");
    }
    TEST_CASE("pslantb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslantb is unimplemented");
    }
    TEST_CASE("pslantr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslantr is unimplemented");
    }
    TEST_CASE("pslap2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslap2d is unimplemented");
    }
    TEST_CASE("pslap2e (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslap2e is unimplemented");
    }
    TEST_CASE("pslapiv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslapiv is unimplemented");
    }
    TEST_CASE("pslarf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslarf is unimplemented");
    }
    TEST_CASE("pslarfb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslarfb is unimplemented");
    }
    TEST_CASE("pslarfg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslarfg is unimplemented");
    }
    TEST_CASE("pslarft (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslarft is unimplemented");
    }
    TEST_CASE("pslartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslartg is unimplemented");
    }
    TEST_CASE("pslascl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslascl is unimplemented");
    }
    TEST_CASE("pslaset (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslaset is unimplemented");
    }
    TEST_CASE("pslauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pslauum is unimplemented");
    }
    TEST_CASE("psorglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psorglq is unimplemented");
    }
    TEST_CASE("psorgql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psorgql is unimplemented");
    }
    TEST_CASE("psorgrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psorgrq is unimplemented");
    }
    TEST_CASE("psormlq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psormlq is unimplemented");
    }
    TEST_CASE("psormql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psormql is unimplemented");
    }
    TEST_CASE("psormrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psormrq is unimplemented");
    }
    TEST_CASE("psrot (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "psrot is unimplemented");
    }
    TEST_CASE("pssygvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssygvd is unimplemented");
    }
    TEST_CASE("pssygvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pssygvx is unimplemented");
    }
    TEST_CASE("pzdotc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzdotc is unimplemented");
    }
    TEST_CASE("pzdotu (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzdotu is unimplemented");
    }
    TEST_CASE("pzgeev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgeev is unimplemented");
    }
    TEST_CASE("pzgeqrf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgeqrf is unimplemented");
    }
    TEST_CASE("pzgerc (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgerc is unimplemented");
    }
    TEST_CASE("pzgeru (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzgeru is unimplemented");
    }
    TEST_CASE("pzggev (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzggev is unimplemented");
    }
    TEST_CASE("pzggevx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzggevx is unimplemented");
    }
    TEST_CASE("pzhegvd (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhegvd is unimplemented");
    }
    TEST_CASE("pzhegvx (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhegvx is unimplemented");
    }
    TEST_CASE("pzhemm (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhemm is unimplemented");
    }
    TEST_CASE("pzhemv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhemv is unimplemented");
    }
    TEST_CASE("pzher (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzher is unimplemented");
    }
    TEST_CASE("pzher2 (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzher2 is unimplemented");
    }
    TEST_CASE("pzher2k (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzher2k is unimplemented");
    }
    TEST_CASE("pzherk (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzherk is unimplemented");
    }
    TEST_CASE("pzhseqr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzhseqr is unimplemented");
    }
    TEST_CASE("pziamax (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pziamax is unimplemented");
    }
    TEST_CASE("pzlacpy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlacpy is unimplemented");
    }
    TEST_CASE("pzlangb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlangb is unimplemented");
    }
    TEST_CASE("pzlange (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlange is unimplemented");
    }
    TEST_CASE("pzlanhb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlanhb is unimplemented");
    }
    TEST_CASE("pzlanhe (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlanhe is unimplemented");
    }
    TEST_CASE("pzlanhs (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlanhs is unimplemented");
    }
    TEST_CASE("pzlansy (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlansy is unimplemented");
    }
    TEST_CASE("pzlantb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlantb is unimplemented");
    }
    TEST_CASE("pzlantr (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlantr is unimplemented");
    }
    TEST_CASE("pzlap2d (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlap2d is unimplemented");
    }
    TEST_CASE("pzlap2e (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlap2e is unimplemented");
    }
    TEST_CASE("pzlapiv (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlapiv is unimplemented");
    }
    TEST_CASE("pzlarf (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlarf is unimplemented");
    }
    TEST_CASE("pzlarfb (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlarfb is unimplemented");
    }
    TEST_CASE("pzlarfg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlarfg is unimplemented");
    }
    TEST_CASE("pzlarft (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlarft is unimplemented");
    }
    TEST_CASE("pzlartg (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlartg is unimplemented");
    }
    TEST_CASE("pzlascl (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlascl is unimplemented");
    }
    TEST_CASE("pzlaset (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlaset is unimplemented");
    }
    TEST_CASE("pzlauum (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzlauum is unimplemented");
    }
    TEST_CASE("pzunglq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzunglq is unimplemented");
    }
    TEST_CASE("pzungql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzungql is unimplemented");
    }
    TEST_CASE("pzungrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzungrq is unimplemented");
    }
    TEST_CASE("pzunmlq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzunmlq is unimplemented");
    }
    TEST_CASE("pzunmql (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzunmql is unimplemented");
    }
    TEST_CASE("pzunmrq (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "pzunmrq is unimplemented");
    }
    TEST_CASE("sgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_batch is unimplemented");
    }
    TEST_CASE("sgemm_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "sgemm_strided is unimplemented");
    }
    TEST_CASE("zgemm_batch (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_batch is unimplemented");
    }
    TEST_CASE("zgemm_strided (unimplemented)");
    {
        int info = -1;
        ASSERT_EQ_INT(0, info, "zgemm_strided is unimplemented");
    }
}

int main(void) {
    test_judge_missing_operations();
    print_test_summary("test_judge_missing");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
