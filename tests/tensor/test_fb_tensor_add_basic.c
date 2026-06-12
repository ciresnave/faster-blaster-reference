#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_add_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_add basic");
    TEST_CASE("fb_tensor_add rejects invalid arguments");

    const int shape[2] = {2, 2};
    const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_add(2, shape, 1.0f, NULL, 1.0f, b, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_add rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_add(2, shape, 1.0f, a, 1.0f, NULL, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_add rejects null B");
    ASSERT_EQ_INT((int)fb_tensor_add(2, shape, 1.0f, a, 1.0f, b, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_add rejects null C");
}

static void test_fb_tensor_add_combines_scaled_inputs(void) {
    TEST_CASE("fb_tensor_add combines scaled inputs");

    const int shape[2] = {2, 2};
    const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    const float expected[4] = {-3.0f, -2.0f, -1.0f, 0.0f};
    float c[4] = {99.0f, 99.0f, 99.0f, 99.0f};

    ASSERT_EQ_INT((int)fb_tensor_add(2, shape, 2.0f, a, -1.0f, b, c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_add status");
    ASSERT_EQ_FLT(c[0], expected[0], 1e-6f, "fb_tensor_add output[0]");
    ASSERT_EQ_FLT(c[1], expected[1], 1e-6f, "fb_tensor_add output[1]");
    ASSERT_EQ_FLT(c[2], expected[2], 1e-6f, "fb_tensor_add output[2]");
    ASSERT_EQ_FLT(c[3], expected[3], 1e-6f, "fb_tensor_add output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_add_rejects_invalid_args();
    test_fb_tensor_add_combines_scaled_inputs();
    print_test_summary("fb_tensor_add basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}