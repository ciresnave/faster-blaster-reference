#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_ttv_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_ttv basic");
    TEST_CASE("fb_tensor_ttv rejects invalid arguments");

    const int shape[2] = {2, 3};
    const float a[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    const float v[3] = {1.0f, 0.0f, -1.0f};
    float c[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_ttv(2, shape, 1.0f, NULL, v, 1, 0.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttv rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_ttv(2, shape, 1.0f, a, NULL, 1, 0.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttv rejects null vector");
    ASSERT_EQ_INT((int)fb_tensor_ttv(2, shape, 1.0f, a, v, 2, 0.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttv rejects invalid mode");
    ASSERT_EQ_INT((int)fb_tensor_ttv(2, shape, 1.0f, a, v, 1, 0.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttv rejects null C");
}

static void test_fb_tensor_ttv_contracts_one_mode(void) {
    TEST_CASE("fb_tensor_ttv contracts a small matrix with a vector");

    const int shape[2] = {2, 3};
    const float a[6] = {
        1.0f, 2.0f, 3.0f,
        4.0f, 5.0f, 6.0f
    };
    const float v[3] = {2.0f, -1.0f, 0.5f};
    float c[2] = {1.0f, 1.0f};

    ASSERT_EQ_INT((int)fb_tensor_ttv(2, shape, 2.0f, a, v, 1, -1.0f, c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_ttv status");
    ASSERT_EQ_FLT(c[0], 2.0f, 1e-5f, "fb_tensor_ttv c[0]");
    ASSERT_EQ_FLT(c[1], 11.0f, 1e-5f, "fb_tensor_ttv c[1]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_ttv_rejects_invalid_arguments();
    test_fb_tensor_ttv_contracts_one_mode();
    print_test_summary("fb_tensor_ttv basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}