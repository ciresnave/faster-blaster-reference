#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_ttm_d_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_ttm_d basic");
    TEST_CASE("fb_tensor_ttm_d rejects invalid arguments");

    const int shape[2] = {2, 2};
    const double a[4] = {1.0, 2.0, 3.0, 4.0};
    const double m[4] = {1.0, 0.0, 0.0, 1.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_ttm_d(2, shape, 1.0, NULL, m, 1, 2, 0.0, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttm_d rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_ttm_d(2, shape, 1.0, a, NULL, 1, 2, 0.0, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttm_d rejects null M");
    ASSERT_EQ_INT((int)fb_tensor_ttm_d(2, shape, 1.0, a, m, -1, 2, 0.0, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttm_d rejects invalid mode");
    ASSERT_EQ_INT((int)fb_tensor_ttm_d(2, shape, 1.0, a, m, 1, 2, 0.0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttm_d rejects null C");
}

static void test_fb_tensor_ttm_d_multiplies_along_selected_mode(void) {
    TEST_CASE("fb_tensor_ttm_d multiplies along one tensor mode");

    const int shape[2] = {2, 2};
    const double a[4] = {
        1.0, 2.0,
        3.0, 4.0
    };
    const double m[4] = {
        1.0, 10.0,
        100.0, 1000.0
    };
    double c[4] = {0.5, 0.5, 0.5, 0.5};

    ASSERT_EQ_INT((int)fb_tensor_ttm_d(2, shape, 1.0, a, m, 1, 2, 1.0, c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_ttm_d status");
    ASSERT_EQ_DBL(c[0], 201.5, 1e-12, "fb_tensor_ttm_d c[0]");
    ASSERT_EQ_DBL(c[1], 2010.5, 1e-12, "fb_tensor_ttm_d c[1]");
    ASSERT_EQ_DBL(c[2], 403.5, 1e-12, "fb_tensor_ttm_d c[2]");
    ASSERT_EQ_DBL(c[3], 4030.5, 1e-12, "fb_tensor_ttm_d c[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_ttm_d_rejects_invalid_arguments();
    test_fb_tensor_ttm_d_multiplies_along_selected_mode();
    print_test_summary("fb_tensor_ttm_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}