#include "fb_tensor.h"
#include "fb_unified.h"
#include "test_common.h"

static void test_fb_reduce_unified_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_reduce_unified basic");
    TEST_CASE("fb_reduce_unified rejects invalid arguments");

    const int shape[2] = {2, 3};
    const int valid_axes[1] = {1};
    const int invalid_axes[1] = {2};
    const float input[6] = {1.0f, -2.0f, 3.0f, 4.0f, 0.0f, -6.0f};
    float output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_reduce_unified(2, shape, NULL, 1, valid_axes, FB_REDUCE_MAX, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_unified rejects null input");
    ASSERT_EQ_INT((int)fb_reduce_unified(2, shape, input, 1, valid_axes, FB_REDUCE_MAX, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_unified rejects null output");
    ASSERT_EQ_INT((int)fb_reduce_unified(2, shape, input, 1, invalid_axes, FB_REDUCE_MAX, output),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_reduce_unified rejects invalid axis");
}

static void test_fb_reduce_unified_dispatches_public_reduce_ops(void) {
    TEST_CASE("fb_reduce_unified dispatches max, min, and norm2");

    const int shape[2] = {2, 3};
    const int axes[1] = {1};
    const float input[6] = {1.0f, -2.0f, 3.0f, 4.0f, 0.0f, -6.0f};
    float max_output[2] = {0.0f, 0.0f};
    float min_output[2] = {0.0f, 0.0f};
    float norm_output[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_reduce_unified(2, shape, input, 1, axes, FB_REDUCE_MAX, max_output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_reduce_unified max status");
    ASSERT_EQ_INT((int)fb_reduce_unified(2, shape, input, 1, axes, FB_REDUCE_MIN, min_output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_reduce_unified min status");
    ASSERT_EQ_INT((int)fb_reduce_unified(2, shape, input, 1, axes, FB_REDUCE_NORM2, norm_output),
                  (int)FB_STATUS_SUCCESS,
                  "fb_reduce_unified norm status");

    ASSERT_EQ_FLT(max_output[0], 3.0f, 1e-6f, "fb_reduce_unified max_output[0]");
    ASSERT_EQ_FLT(max_output[1], 4.0f, 1e-6f, "fb_reduce_unified max_output[1]");
    ASSERT_EQ_FLT(min_output[0], -2.0f, 1e-6f, "fb_reduce_unified min_output[0]");
    ASSERT_EQ_FLT(min_output[1], -6.0f, 1e-6f, "fb_reduce_unified min_output[1]");
    ASSERT_EQ_FLT(norm_output[0], 3.7416575f, 1e-5f, "fb_reduce_unified norm_output[0]");
    ASSERT_EQ_FLT(norm_output[1], 7.2111025f, 1e-5f, "fb_reduce_unified norm_output[1]");
}

int main(void) {
    reset_test_stats();
    test_fb_reduce_unified_rejects_invalid_arguments();
    test_fb_reduce_unified_dispatches_public_reduce_ops();
    print_test_summary("fb_reduce_unified basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}