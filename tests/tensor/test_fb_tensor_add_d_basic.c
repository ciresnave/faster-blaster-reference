#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_add_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_add_d basic");
    TEST_CASE("fb_tensor_add_d rejects invalid arguments");

    const int shape[2] = {2, 2};
    const double a[4] = {1.0, 2.0, 3.0, 4.0};
    const double b[4] = {5.0, 6.0, 7.0, 8.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_add_d(2, shape, 1.0, NULL, 1.0, b, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_add_d rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_add_d(2, shape, 1.0, a, 1.0, NULL, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_add_d rejects null B");
    ASSERT_EQ_INT((int)fb_tensor_add_d(2, shape, 1.0, a, 1.0, b, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_add_d rejects null C");
}

static void test_fb_tensor_add_d_combines_inputs(void) {
    TEST_CASE("fb_tensor_add_d combines scaled inputs");

    const int shape[2] = {2, 2};
    const double a[4] = {1.0, 2.0, 3.0, 4.0};
    const double b[4] = {5.0, 6.0, 7.0, 8.0};
    const double expected[4] = {-3.0, -2.0, -1.0, 0.0};
    double c[4] = {99.0, 99.0, 99.0, 99.0};

    ASSERT_EQ_INT((int)fb_tensor_add_d(2, shape, 2.0, a, -1.0, b, c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_add_d status");
    ASSERT_EQ_DBL(c[0], expected[0], 1e-12, "fb_tensor_add_d output[0]");
    ASSERT_EQ_DBL(c[1], expected[1], 1e-12, "fb_tensor_add_d output[1]");
    ASSERT_EQ_DBL(c[2], expected[2], 1e-12, "fb_tensor_add_d output[2]");
    ASSERT_EQ_DBL(c[3], expected[3], 1e-12, "fb_tensor_add_d output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_add_d_rejects_invalid_args();
    test_fb_tensor_add_d_combines_inputs();
    print_test_summary("fb_tensor_add_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}