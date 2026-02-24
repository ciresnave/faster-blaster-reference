/*
 * test_fb_other_ops_basic.c
 *
 * Basic per-op tests for fb_other appendix symbols.
 */

#include "fb_lpgemm.h"
#include "fb_stats.h"
#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_linear_regression_fit(void) {
    float X[3] = {1.0F, 2.0F, 3.0F};
    float y[3] = {3.0F, 5.0F, 7.0F};
    float coef[1] = {0.0F};
    float intercept = 0.0F;
    fb_status_t status = fb_linear_regression_fit(X, y, 3, 1, coef, &intercept);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "linear_regression_fit status");
}

static void test_fb_linear_regression_predict(void) {
    float X[2] = {4.0F, 5.0F};
    float coef[1] = {2.0F};
    float predictions[2] = {0.0F, 0.0F};
    fb_status_t status = fb_linear_regression_predict(X, coef, 1.0F, 2, 1, predictions);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "linear_regression_predict status");
    ASSERT_EQ_FLT(predictions[0], 9.0F, 1e-4F, "prediction[0]");
    ASSERT_EQ_FLT(predictions[1], 11.0F, 1e-4F, "prediction[1]");
}

static void test_fb_linear_regression_score(void) {
    float X[3] = {1.0F, 2.0F, 3.0F};
    float y[3] = {3.0F, 5.0F, 7.0F};
    float coef[1] = {2.0F};
    float score = 0.0F;
    fb_status_t status = fb_linear_regression_score(X, y, coef, 1.0F, 3, 1, &score);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "linear_regression_score status");
    ASSERT_TRUE(score > 0.99F, "R^2 is high");
}

static void test_fb_ridge_regression_fit(void) {
    float X[3] = {1.0F, 2.0F, 3.0F};
    float y[3] = {3.0F, 5.0F, 7.0F};
    float coef[1] = {0.0F};
    float intercept = 0.0F;
    fb_status_t status = fb_ridge_regression_fit(X, y, 3, 1, 0.01F, coef, &intercept);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "ridge_regression_fit status");
}

static void test_fb_lasso_regression_fit(void) {
    float X[3] = {1.0F, 2.0F, 3.0F};
    float y[3] = {3.0F, 5.0F, 7.0F};
    float coef[1] = {0.0F};
    float intercept = 0.0F;
    fb_status_t status = fb_lasso_regression_fit(X, y, 3, 1, 0.001F, coef, &intercept);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "lasso_regression_fit status");
}

static void test_fb_elastic_net_fit(void) {
    float X[3] = {1.0F, 2.0F, 3.0F};
    float y[3] = {3.0F, 5.0F, 7.0F};
    float coef[1] = {0.0F};
    float intercept = 0.0F;
    fb_status_t status = fb_elastic_net_fit(X, y, 3, 1, 0.01F, 0.5F, coef, &intercept);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "elastic_net_fit status");
}

static void test_fb_logistic_regression_fit(void) {
    float X[8] = {0.0F, 0.0F, 0.0F, 1.0F, 1.0F, 0.0F, 1.0F, 1.0F};
    float y[4] = {0.0F, 0.0F, 1.0F, 1.0F};
    float coef[2] = {0.0F, 0.0F};
    float intercept = 0.0F;
    fb_status_t status = fb_logistic_regression_fit(X, y, 4, 2, 64, coef, &intercept);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "logistic_regression_fit status");
}

static void test_fb_logistic_regression_predict_proba(void) {
    float X[4] = {0.0F, 0.0F, 1.0F, 1.0F};
    float coef[2] = {2.0F, 2.0F};
    float proba[2] = {0.0F, 0.0F};
    fb_status_t status = fb_logistic_regression_predict_proba(X, coef, -1.0F, 2, 2, proba);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "logistic_regression_predict_proba status");
    ASSERT_TRUE(proba[0] >= 0.0F && proba[0] <= 1.0F, "proba[0] in [0,1]");
    ASSERT_TRUE(proba[1] >= 0.0F && proba[1] <= 1.0F, "proba[1] in [0,1]");
}

static void test_fb_logistic_regression_predict(void) {
    float X[4] = {0.0F, 0.0F, 1.0F, 1.0F};
    float coef[2] = {2.0F, 2.0F};
    int pred[2] = {-1, -1};
    fb_status_t status = fb_logistic_regression_predict(X, coef, -1.0F, 2, 2, pred);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "logistic_regression_predict status");
    ASSERT_TRUE((pred[0] == 0 || pred[0] == 1) && (pred[1] == 0 || pred[1] == 1), "labels are binary");
}

static void test_fb_kmeans_fit(void) {
    float data[6] = {1.0F, 1.1F, 1.2F, 9.0F, 9.1F, 9.2F};
    float centroids[2] = {0.0F, 0.0F};
    int labels[6] = {-1, -1, -1, -1, -1, -1};
    fb_status_t status = fb_kmeans_fit(data, 6, 1, 2, 50, centroids, labels);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "kmeans_fit status");
}

static void test_fb_kmeans_predict(void) {
    float data[4] = {1.0F, 1.2F, 8.9F, 9.1F};
    float centroids[2] = {1.1F, 9.0F};
    int labels[4] = {-1, -1, -1, -1};
    fb_status_t status = fb_kmeans_predict(data, centroids, 2, 1, 4, labels);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "kmeans_predict status");
}

static void test_fb_kmeans_inertia(void) {
    float data[4] = {1.0F, 1.2F, 8.9F, 9.1F};
    float centroids[2] = {1.1F, 9.0F};
    int labels[4] = {0, 0, 1, 1};
    float inertia = 0.0F;
    fb_status_t status = fb_kmeans_inertia(data, centroids, labels, 4, 1, 2, &inertia);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "kmeans_inertia status");
    ASSERT_TRUE(inertia >= 0.0F, "inertia non-negative");
}

static void test_fb_dbscan_fit(void) {
    float data[6] = {1.0F, 1.1F, 1.2F, 9.0F, 9.1F, 9.2F};
    int labels[6] = {-1, -1, -1, -1, -1, -1};
    int n_clusters = 0;
    fb_status_t status = fb_dbscan_fit(data, 6, 1, 0.5F, 2, labels, &n_clusters);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "dbscan_fit status");
    ASSERT_TRUE(n_clusters >= 0, "dbscan cluster count valid");
}

static void test_fb_hierarchical_fit(void) {
    float data[6] = {1.0F, 1.1F, 1.2F, 9.0F, 9.1F, 9.2F};
    float dist[36] = {0.0F};
    fb_status_t status = fb_hierarchical_fit(data, 6, 1, 0, dist);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "hierarchical_fit status");
}

static void test_fb_hierarchical_cut(void) {
    float dist[16] = {
        0.0F, 1.0F, 9.0F, 10.0F,
        1.0F, 0.0F, 8.0F, 9.0F,
        9.0F, 8.0F, 0.0F, 1.0F,
        10.0F, 9.0F, 1.0F, 0.0F
    };
    int labels[4] = {-1, -1, -1, -1};
    fb_status_t status = fb_hierarchical_cut(dist, 4, 2, labels);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "hierarchical_cut status");
}

static void test_fb_agglomerative_fit(void) {
    float data[6] = {1.0F, 1.1F, 1.2F, 9.0F, 9.1F, 9.2F};
    int labels[6] = {-1, -1, -1, -1, -1, -1};
    fb_status_t status = fb_agglomerative_fit(data, 6, 1, 2, 0, labels);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "agglomerative_fit status");
}

static void test_fb_normalize(void) {
    float data[3] = {3.0F, 4.0F, 0.0F};
    float out[3] = {0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_normalize(data, 3, 2, out);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "normalize status");
}

static void test_fb_gemm_fp8_e4m3(void) {
    float A[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float B[4] = {5.0F, 6.0F, 7.0F, 8.0F};
    float C[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_gemm_fp8_e4m3(2, 2, 2, 1.0F, A, B, 0.0F, C);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "gemm_fp8_e4m3 status");
}

static void test_fb_gemm_int4(void) {
    float A[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float B[4] = {5.0F, 6.0F, 7.0F, 8.0F};
    float C[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_gemm_int4(2, 2, 2, 1.0F, A, B, 0.0F, C);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "gemm_int4 status");
}

static void test_fb_gemm_fused_bias_add(void) {
    float A[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float B[4] = {2.0F, 0.0F, 0.0F, 2.0F};
    float C[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {1.0F, 1.0F};
    fb_status_t status = fb_gemm_fused_bias_add(2, 2, 2, 1.0F, A, B, 0.0F, C, bias);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "gemm_fused_bias_add status");
}

static void test_fb_gemm_fused_relu(void) {
    float A[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float B[4] = {-2.0F, 0.0F, 0.0F, -2.0F};
    float C[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {1.0F, 1.0F};
    fb_status_t status = fb_gemm_fused_relu(2, 2, 2, 1.0F, A, B, 0.0F, C, bias);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "gemm_fused_relu status");
}

static void test_fb_gemm_fused_gelu(void) {
    float A[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float B[4] = {2.0F, 0.0F, 0.0F, 2.0F};
    float C[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {0.0F, 0.0F};
    fb_status_t status = fb_gemm_fused_gelu(2, 2, 2, 1.0F, A, B, 0.0F, C, bias);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "gemm_fused_gelu status");
}

static void test_fb_gemm_fused_silu(void) {
    float A[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float B[4] = {2.0F, 0.0F, 0.0F, 2.0F};
    float C[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {0.5F, 0.5F};
    fb_status_t status = fb_gemm_fused_silu(2, 2, 2, 1.0F, A, B, 0.0F, C, bias);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "gemm_fused_silu status");
}

static void test_fb_gemm_fused_swish(void) {
    float A[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float B[4] = {2.0F, 0.0F, 0.0F, 2.0F};
    float C[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {0.5F, 0.5F};
    fb_status_t status = fb_gemm_fused_swish(2, 2, 2, 1.0F, A, B, 0.0F, C, bias);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "gemm_fused_swish status");
}

static void test_fb_gemm_fused_scale_act(void) {
    float A[4] = {1.0F, 0.0F, 0.0F, 1.0F};
    float B[4] = {2.0F, 0.0F, 0.0F, 2.0F};
    float C[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float bias[2] = {0.5F, 0.5F};
    fb_status_t status = fb_gemm_fused_scale_act(2, 2, 2, 1.0F, A, B, 0.0F, C, bias, 0.5F, 1);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "gemm_fused_scale_act status");
}

static void test_fb_einsum(void) {
    int shape_A[2] = {2, 2};
    int shape_B[2] = {2, 2};
    int shape_C[2] = {2, 2};
    int modes_A[2] = {0, 1};
    int modes_B[2] = {1, 2};
    int modes_C[2] = {0, 2};
    float A[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float B[4] = {5.0F, 6.0F, 7.0F, 8.0F};
    float C[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_einsum(2, shape_A, A, 2, shape_B, B, 2, shape_C, C, modes_A, modes_B, modes_C);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "einsum status");
    ASSERT_EQ_FLT(C[0], 19.0F, 1e-4F, "einsum C00");
}

static void test_fb_tensor_contract_batched(void) {
    int shape_A[2] = {2, 2};
    int shape_B[2] = {2, 2};
    int shape_C[2] = {2, 2};
    int modes_A[2] = {0, 1};
    int modes_B[2] = {1, 2};
    int modes_C[2] = {0, 2};

    float A[8] = {1.0F, 2.0F, 3.0F, 4.0F, 1.0F, 0.0F, 0.0F, 1.0F};
    float B[8] = {5.0F, 6.0F, 7.0F, 8.0F, 2.0F, 0.0F, 0.0F, 2.0F};
    float C[8] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};

    fb_status_t status = fb_tensor_contract_batched(
        2,
        2, shape_A, A, 4,
        2, shape_B, B, 4,
        2, shape_C, C, 4,
        modes_A, modes_B, modes_C,
        1.0F, 0.0F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "tensor_contract_batched status");
    ASSERT_EQ_FLT(C[0], 19.0F, 1e-4F, "tensor_contract_batched first batch");
}

static void test_fb_tensor_transpose_scale(void) {
    int shape[2] = {2, 2};
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_tensor_transpose_scale(2, shape, input, 0, 1, 2.0F, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "tensor_transpose_scale status");
    ASSERT_EQ_FLT(output[0], 2.0F, 1e-5F, "transpose_scale[0]");
    ASSERT_EQ_FLT(output[1], 6.0F, 1e-5F, "transpose_scale[1]");
    ASSERT_EQ_FLT(output[2], 4.0F, 1e-5F, "transpose_scale[2]");
    ASSERT_EQ_FLT(output[3], 8.0F, 1e-5F, "transpose_scale[3]");
}

int main(void) {
    test_fb_agglomerative_fit();
    test_fb_dbscan_fit();
    test_fb_einsum();
    test_fb_elastic_net_fit();
    test_fb_gemm_fp8_e4m3();
    test_fb_gemm_fused_bias_add();
    test_fb_gemm_fused_gelu();
    test_fb_gemm_fused_relu();
    test_fb_gemm_fused_scale_act();
    test_fb_gemm_fused_silu();
    test_fb_gemm_fused_swish();
    test_fb_gemm_int4();
    test_fb_hierarchical_cut();
    test_fb_hierarchical_fit();
    test_fb_kmeans_fit();
    test_fb_kmeans_inertia();
    test_fb_kmeans_predict();
    test_fb_lasso_regression_fit();
    test_fb_linear_regression_fit();
    test_fb_linear_regression_predict();
    test_fb_linear_regression_score();
    test_fb_logistic_regression_fit();
    test_fb_logistic_regression_predict();
    test_fb_logistic_regression_predict_proba();
    test_fb_normalize();
    test_fb_ridge_regression_fit();
    test_fb_tensor_contract_batched();
    test_fb_tensor_transpose_scale();

    printf("Results: %d/%d passed\n", global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
