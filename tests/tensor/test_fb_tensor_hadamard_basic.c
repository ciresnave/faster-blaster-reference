#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_hadamard_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_hadamard basic");
    TEST_CASE("fb_tensor_hadamard rejects invalid arguments");

    const int shape[2] = {2, 2};
    const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    float c[4] = {1.0f, 1.0f, 1.0f, 1.0f};

    ASSERT_EQ_INT((int)fb_tensor_hadamard(2, shape, 1.0f, NULL, b, 1.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_hadamard rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_hadamard(2, shape, 1.0f, a, NULL, 1.0f, c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_hadamard rejects null B");
    ASSERT_EQ_INT((int)fb_tensor_hadamard(2, shape, 1.0f, a, b, 1.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_hadamard rejects null C");
}

static void test_fb_tensor_hadamard_multiplies_elementwise(void) {
    TEST_CASE("fb_tensor_hadamard multiplies elementwise");

    const int shape[2] = {2, 2};
    const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    const float expected[4] = {4.0f, 11.0f, 20.0f, 31.0f};
    float c[4] = {1.0f, 1.0f, 1.0f, 1.0f};

    ASSERT_EQ_INT((int)fb_tensor_hadamard(2, shape, 1.0f, a, b, -1.0f, c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_hadamard status");
    ASSERT_EQ_FLT(c[0], expected[0], 1e-6f, "fb_tensor_hadamard output[0]");
    ASSERT_EQ_FLT(c[1], expected[1], 1e-6f, "fb_tensor_hadamard output[1]");
    ASSERT_EQ_FLT(c[2], expected[2], 1e-6f, "fb_tensor_hadamard output[2]");
    ASSERT_EQ_FLT(c[3], expected[3], 1e-6f, "fb_tensor_hadamard output[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_hadamard_rejects_invalid_args();
    test_fb_tensor_hadamard_multiplies_elementwise();
    print_test_summary("fb_tensor_hadamard basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}