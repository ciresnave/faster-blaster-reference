#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_ttm_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_ttm basic");
    TEST_CASE("fb_tensor_ttm rejects invalid arguments");

    const int shape[2] = {2, 2};
    const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float m[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_ttm(2, shape, 1.0f, NULL, m, 1, 2, 0.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttm rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_ttm(2, shape, 1.0f, a, NULL, 1, 2, 0.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttm rejects null M");
    ASSERT_EQ_INT((int)fb_tensor_ttm(2, shape, 1.0f, a, m, -1, 2, 0.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttm rejects invalid mode");
    ASSERT_EQ_INT((int)fb_tensor_ttm(2, shape, 1.0f, a, m, 1, 2, 0.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_ttm rejects null C");
}

static void test_fb_tensor_ttm_multiplies_along_selected_mode(void) {
    TEST_CASE("fb_tensor_ttm multiplies along one tensor mode");

    const int shape[2] = {2, 2};
    const float a[4] = {
        1.0f, 2.0f,
        3.0f, 4.0f
    };
    const float m[4] = {
        1.0f, 10.0f,
        100.0f, 1000.0f
    };
    float c[4] = {0.5f, 0.5f, 0.5f, 0.5f};

    ASSERT_EQ_INT((int)fb_tensor_ttm(2, shape, 1.0f, a, m, 1, 2, 1.0f, c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_ttm status");
    ASSERT_EQ_FLT(c[0], 201.5f, 1e-4f, "fb_tensor_ttm c[0]");
    ASSERT_EQ_FLT(c[1], 2010.5f, 1e-4f, "fb_tensor_ttm c[1]");
    ASSERT_EQ_FLT(c[2], 403.5f, 1e-4f, "fb_tensor_ttm c[2]");
    ASSERT_EQ_FLT(c[3], 4030.5f, 1e-4f, "fb_tensor_ttm c[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_ttm_rejects_invalid_arguments();
    test_fb_tensor_ttm_multiplies_along_selected_mode();
    print_test_summary("fb_tensor_ttm basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}