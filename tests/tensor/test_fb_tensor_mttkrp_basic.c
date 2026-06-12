#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_mttkrp_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_mttkrp basic");
    TEST_CASE("fb_tensor_mttkrp rejects invalid arguments");

    const int shape[3] = {2, 2, 2};
    const float tensor[8] = {
        1.0f, 2.0f, 3.0f, 4.0f,
        5.0f, 6.0f, 7.0f, 8.0f
    };
    const float factor0[2] = {1.0f, 1.0f};
    const float factor1[2] = {1.0f, 2.0f};
    const float factor2[2] = {3.0f, 4.0f};
    const float *const matrices[3] = {factor0, factor1, factor2};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_mttkrp(3, shape, NULL, matrices, 1, 0, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_mttkrp rejects null tensor");
    ASSERT_EQ_INT((int)fb_tensor_mttkrp(3, shape, tensor, NULL, 1, 0, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_mttkrp rejects null matrices");
    ASSERT_EQ_INT((int)fb_tensor_mttkrp(3, shape, tensor, matrices, 1, 3, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_mttkrp rejects invalid mode");
    ASSERT_EQ_INT((int)fb_tensor_mttkrp(3, shape, tensor, matrices, 1, 0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_mttkrp rejects null output");
}

static void test_fb_tensor_mttkrp_computes_rank_one_product(void) {
    TEST_CASE("fb_tensor_mttkrp computes a small deterministic rank-one product");

    const int shape[3] = {2, 2, 2};
    const float tensor[8] = {
        1.0f, 2.0f, 3.0f, 4.0f,
        5.0f, 6.0f, 7.0f, 8.0f
    };
    const float factor0[2] = {1.0f, 1.0f};
    const float factor1[2] = {1.0f, 2.0f};
    const float factor2[2] = {3.0f, 4.0f};
    const float *const matrices[3] = {factor0, factor1, factor2};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_mttkrp(3, shape, tensor, matrices, 1, 0, output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_mttkrp status");
    ASSERT_EQ_FLT(output[0], 61.0f, 1e-5f, "fb_tensor_mttkrp output[0]");
    ASSERT_EQ_FLT(output[1], 145.0f, 1e-5f, "fb_tensor_mttkrp output[1]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_mttkrp_rejects_invalid_arguments();
    test_fb_tensor_mttkrp_computes_rank_one_product();
    print_test_summary("fb_tensor_mttkrp basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}