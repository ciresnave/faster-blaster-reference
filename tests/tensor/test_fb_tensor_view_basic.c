#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_view_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_view basic");
    TEST_CASE("fb_tensor_view rejects invalid arguments");

    const int shape_out[2] = {3, 2};

    ASSERT_EQ_INT((int)fb_tensor_view(6, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_view rejects null shape");
    ASSERT_EQ_INT((int)fb_tensor_view(5, 2, shape_out),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_view rejects mismatched element count");
}

static void test_fb_tensor_view_validates_compatible_shape(void) {
    TEST_CASE("fb_tensor_view accepts a compatible logical shape");

    const int shape_out[2] = {3, 2};

    ASSERT_EQ_INT((int)fb_tensor_view(6, 2, shape_out),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_view status");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_view_rejects_invalid_arguments();
    test_fb_tensor_view_validates_compatible_shape();
    print_test_summary("fb_tensor_view basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}