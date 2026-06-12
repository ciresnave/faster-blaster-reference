#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_contract_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_contract basic");
    TEST_CASE("fb_tensor_contract rejects invalid arguments");

    const int shape_a[2] = {2, 2};
    const int shape_b[2] = {2, 2};
    const int shape_c[2] = {2, 2};
    const int modes_a[2] = {0, 1};
    const int modes_b[2] = {1, 2};
    const int modes_c[2] = {0, 2};
    const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_tensor_contract(2, shape_a, NULL,
                                          2, shape_b, b,
                                          2, shape_c, c,
                                          1.0f, 0.0f,
                                          modes_a, modes_b, modes_c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_contract(2, shape_a, a,
                                          2, shape_b, NULL,
                                          2, shape_c, c,
                                          1.0f, 0.0f,
                                          modes_a, modes_b, modes_c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract rejects null B");
    ASSERT_EQ_INT((int)fb_tensor_contract(2, shape_a, a,
                                          2, shape_b, b,
                                          2, shape_c, NULL,
                                          1.0f, 0.0f,
                                          modes_a, modes_b, modes_c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract rejects null C");
}

static void test_fb_tensor_contract_computes_matrix_product(void) {
    TEST_CASE("fb_tensor_contract computes a tiny contraction");

    const int shape_a[2] = {2, 2};
    const int shape_b[2] = {2, 2};
    const int shape_c[2] = {2, 2};
    const int modes_a[2] = {0, 1};
    const int modes_b[2] = {1, 2};
    const int modes_c[2] = {0, 2};
    const float a[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float b[4] = {5.0f, 6.0f, 7.0f, 8.0f};
    float c[4] = {1.0f, 1.0f, 1.0f, 1.0f};

    ASSERT_EQ_INT((int)fb_tensor_contract(2, shape_a, a,
                                          2, shape_b, b,
                                          2, shape_c, c,
                                          1.0f, 1.0f,
                                          modes_a, modes_b, modes_c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_contract status");
    ASSERT_EQ_FLT(c[0], 20.0f, 1e-5f, "fb_tensor_contract c[0]");
    ASSERT_EQ_FLT(c[1], 23.0f, 1e-5f, "fb_tensor_contract c[1]");
    ASSERT_EQ_FLT(c[2], 44.0f, 1e-5f, "fb_tensor_contract c[2]");
    ASSERT_EQ_FLT(c[3], 51.0f, 1e-5f, "fb_tensor_contract c[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_contract_rejects_invalid_arguments();
    test_fb_tensor_contract_computes_matrix_product();
    print_test_summary("fb_tensor_contract basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}