#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_ttv_d_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_ttv_d basic");
    TEST_CASE("fb_tensor_ttv_d rejects invalid arguments");

    const int shape[2] = {2, 3};
    const double a[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    const double v[3] = {1.0, 0.0, -1.0};
    double c[2] = {0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_ttv_d(2, shape, 1.0, NULL, v, 1, 0.0, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttv_d rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_ttv_d(2, shape, 1.0, a, NULL, 1, 0.0, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttv_d rejects null vector");
    ASSERT_EQ_INT((int)fb_tensor_ttv_d(2, shape, 1.0, a, v, 2, 0.0, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttv_d rejects invalid mode");
    ASSERT_EQ_INT((int)fb_tensor_ttv_d(2, shape, 1.0, a, v, 1, 0.0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttv_d rejects null C");
}

static void test_fb_tensor_ttv_d_contracts_one_mode(void) {
    TEST_CASE("fb_tensor_ttv_d contracts a small matrix with a vector");

    const int shape[2] = {2, 3};
    const double a[6] = {
        1.0, 2.0, 3.0,
        4.0, 5.0, 6.0
    };
    const double v[3] = {2.0, -1.0, 0.5};
    double c[2] = {1.0, 1.0};

    ASSERT_EQ_INT((int)fb_tensor_ttv_d(2, shape, 2.0, a, v, 1, -1.0, c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_ttv_d status");
    ASSERT_EQ_DBL(c[0], 2.0, 1e-12, "fb_tensor_ttv_d c[0]");
    ASSERT_EQ_DBL(c[1], 11.0, 1e-12, "fb_tensor_ttv_d c[1]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_ttv_d_rejects_invalid_arguments();
    test_fb_tensor_ttv_d_contracts_one_mode();
    print_test_summary("fb_tensor_ttv_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}