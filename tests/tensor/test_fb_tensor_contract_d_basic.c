#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_contract_d_rejects_invalid_arguments(void) {
    TEST_SUITE("fb_tensor_contract_d basic");
    TEST_CASE("fb_tensor_contract_d rejects invalid arguments");

    const int shape_a[2] = {2, 2};
    const int shape_b[2] = {2, 2};
    const int shape_c[2] = {2, 2};
    const int modes_a[2] = {0, 1};
    const int modes_b[2] = {1, 2};
    const int modes_c[2] = {0, 2};
    const double a[4] = {1.0, 2.0, 3.0, 4.0};
    const double b[4] = {5.0, 6.0, 7.0, 8.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};

    ASSERT_EQ_INT((int)fb_tensor_contract_d(2, shape_a, NULL,
                                            2, shape_b, b,
                                            2, shape_c, c,
                                            1.0, 0.0,
                                            modes_a, modes_b, modes_c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract_d rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_contract_d(2, shape_a, a,
                                            2, shape_b, NULL,
                                            2, shape_c, c,
                                            1.0, 0.0,
                                            modes_a, modes_b, modes_c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract_d rejects null B");
    ASSERT_EQ_INT((int)fb_tensor_contract_d(2, shape_a, a,
                                            2, shape_b, b,
                                            2, shape_c, NULL,
                                            1.0, 0.0,
                                            modes_a, modes_b, modes_c),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract_d rejects null C");
}

static void test_fb_tensor_contract_d_applies_mode_labeled_matrix_product(void) {
    TEST_CASE("fb_tensor_contract_d applies alpha and beta to a labeled matrix product");

    const int shape_a[2] = {2, 3};
    const int shape_b[2] = {3, 2};
    const int shape_c[2] = {2, 2};
    const int modes_a[2] = {0, 1};
    const int modes_b[2] = {1, 2};
    const int modes_c[2] = {0, 2};
    const double a[6] = {
        1.0, 2.0, 3.0,
        4.0, 5.0, 6.0
    };
    const double b[6] = {
        7.0, 8.0,
        9.0, 10.0,
        11.0, 12.0
    };
    double c[4] = {0.5, -1.0, 1.5, 2.0};

    ASSERT_EQ_INT((int)fb_tensor_contract_d(2, shape_a, a,
                                            2, shape_b, b,
                                            2, shape_c, c,
                                            0.5, 2.0,
                                            modes_a, modes_b, modes_c),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_contract_d status");

    ASSERT_EQ_DBL(c[0], 30.0, 1e-12, "fb_tensor_contract_d c[0]");
    ASSERT_EQ_DBL(c[1], 30.0, 1e-12, "fb_tensor_contract_d c[1]");
    ASSERT_EQ_DBL(c[2], 72.5, 1e-12, "fb_tensor_contract_d c[2]");
    ASSERT_EQ_DBL(c[3], 81.0, 1e-12, "fb_tensor_contract_d c[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_contract_d_rejects_invalid_arguments();
    test_fb_tensor_contract_d_applies_mode_labeled_matrix_product();
    print_test_summary("fb_tensor_contract_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}