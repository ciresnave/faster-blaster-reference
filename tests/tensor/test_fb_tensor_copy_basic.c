#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_copy_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_copy basic");
    TEST_CASE("fb_tensor_copy rejects invalid arguments");

    const int shape[2] = {2, 2};
    const float src[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float dst[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_copy(2, shape, NULL, dst),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_copy rejects null source");
    ASSERT_EQ_INT((int)fb_tensor_copy(2, shape, src, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_copy rejects null destination");
}

static void test_fb_tensor_copy_copies_all_elements(void) {
    TEST_CASE("fb_tensor_copy copies all elements");

    const int shape[2] = {2, 2};
    const float src[4] = {1.0f, -2.0f, 3.5f, -4.5f};
    const float expected[4] = {1.0f, -2.0f, 3.5f, -4.5f};
    float dst[4] = {10.0f, 20.0f, 30.0f, 40.0f};

    ASSERT_EQ_INT((int)fb_tensor_copy(2, shape, src, dst),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_copy status");
    ASSERT_EQ_FLT(dst[0], expected[0], 1e-6f, "fb_tensor_copy output[0]");
    ASSERT_EQ_FLT(dst[1], expected[1], 1e-6f, "fb_tensor_copy output[1]");
    ASSERT_EQ_FLT(dst[2], expected[2], 1e-6f, "fb_tensor_copy output[2]");
    ASSERT_EQ_FLT(dst[3], expected[3], 1e-6f, "fb_tensor_copy output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_copy_rejects_invalid_args();
    test_fb_tensor_copy_copies_all_elements();
    print_test_summary("fb_tensor_copy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}