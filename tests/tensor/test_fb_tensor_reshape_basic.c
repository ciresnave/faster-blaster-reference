#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_reshape_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_reshape basic");
    TEST_CASE("fb_tensor_reshape rejects invalid arguments");

    const int shape_out[2] = {3, 2};
    const float src[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float dst[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_reshape(6, NULL, dst, 2, shape_out),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reshape rejects null src");
    ASSERT_EQ_INT((int)fb_tensor_reshape(6, src, NULL, 2, shape_out),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reshape rejects null dst");
    ASSERT_EQ_INT((int)fb_tensor_reshape(6, src, dst, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reshape rejects null shape");
    ASSERT_EQ_INT((int)fb_tensor_reshape(5, src, dst, 2, shape_out),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_reshape rejects mismatched element count");
}

static void test_fb_tensor_reshape_copies_data_when_shape_matches(void) {
    TEST_CASE("fb_tensor_reshape copies data when the element count matches");

    const int shape_out[2] = {3, 2};
    const float src[6] = {1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    float dst[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_reshape(6, src, dst, 2, shape_out),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_reshape status");
    ASSERT_EQ_FLT(dst[0], 1.0f, 1e-6f, "fb_tensor_reshape dst[0]");
    ASSERT_EQ_FLT(dst[1], 2.0f, 1e-6f, "fb_tensor_reshape dst[1]");
    ASSERT_EQ_FLT(dst[2], 3.0f, 1e-6f, "fb_tensor_reshape dst[2]");
    ASSERT_EQ_FLT(dst[3], 4.0f, 1e-6f, "fb_tensor_reshape dst[3]");
    ASSERT_EQ_FLT(dst[4], 5.0f, 1e-6f, "fb_tensor_reshape dst[4]");
    ASSERT_EQ_FLT(dst[5], 6.0f, 1e-6f, "fb_tensor_reshape dst[5]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_reshape_rejects_invalid_arguments();
    test_fb_tensor_reshape_copies_data_when_shape_matches();
    print_test_summary("fb_tensor_reshape basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}