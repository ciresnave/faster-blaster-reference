#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_copy_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_copy_d basic");
    TEST_CASE("fb_tensor_copy_d rejects invalid arguments");

    const int shape[2] = {2, 2};
    const double src[4] = {1.0, 2.0, 3.0, 4.0};
    double dst[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_copy_d(2, shape, NULL, dst),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_copy_d rejects null source");
    ASSERT_EQ_INT((int)fb_tensor_copy_d(2, shape, src, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_copy_d rejects null destination");
}

static void test_fb_tensor_copy_d_copies_all_elements(void) {
    TEST_CASE("fb_tensor_copy_d copies all elements");

    const int shape[2] = {2, 2};
    const double src[4] = {1.0, -2.0, 3.5, -4.5};
    const double expected[4] = {1.0, -2.0, 3.5, -4.5};
    double dst[4] = {10.0, 20.0, 30.0, 40.0};

    ASSERT_EQ_INT((int)fb_tensor_copy_d(2, shape, src, dst),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_copy_d status");
    ASSERT_EQ_DBL(dst[0], expected[0], 1e-12, "fb_tensor_copy_d output[0]");
    ASSERT_EQ_DBL(dst[1], expected[1], 1e-12, "fb_tensor_copy_d output[1]");
    ASSERT_EQ_DBL(dst[2], expected[2], 1e-12, "fb_tensor_copy_d output[2]");
    ASSERT_EQ_DBL(dst[3], expected[3], 1e-12, "fb_tensor_copy_d output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_copy_d_rejects_invalid_args();
    test_fb_tensor_copy_d_copies_all_elements();
    print_test_summary("fb_tensor_copy_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}