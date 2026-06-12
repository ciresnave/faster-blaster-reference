#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_contract_batched_d_rejects_invalid_args(void) {
    TEST_SUITE("fb_tensor_contract_batched_d basic");
    TEST_CASE("fb_tensor_contract_batched_d rejects invalid arguments");

    const int shape_a[2] = {2, 2};
    const int shape_b[2] = {2, 2};
    const int shape_c[2] = {2, 2};
    const double a[4] = {1.0, 0.0, 0.0, 1.0};
    const double b[4] = {1.0, 2.0, 3.0, 4.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};
    const int modes_a[2] = {0, 1};
    const int modes_b[2] = {1, 2};
    const int modes_c[2] = {0, 2};

    ASSERT_EQ_INT((int)fb_tensor_contract_batched_d(0,
                                                    2, shape_a, a, 4,
                                                    2, shape_b, b, 4,
                                                    2, shape_c, c, 4,
                                                    modes_a, modes_b, modes_c,
                                                    1.0, 0.0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract_batched_d rejects nonpositive batch count");
    ASSERT_EQ_INT((int)fb_tensor_contract_batched_d(1,
                                                    2, shape_a, NULL, 4,
                                                    2, shape_b, b, 4,
                                                    2, shape_c, c, 4,
                                                    modes_a, modes_b, modes_c,
                                                    1.0, 0.0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract_batched_d rejects null A");
    ASSERT_EQ_INT((int)fb_tensor_contract_batched_d(1,
                                                    2, shape_a, a, 4,
                                                    2, shape_b, b, 4,
                                                    2, shape_c, NULL, 4,
                                                    modes_a, modes_b, modes_c,
                                                    1.0, 0.0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract_batched_d rejects null C");
}

static void test_fb_tensor_contract_batched_d_processes_each_batch(void) {
    TEST_CASE("fb_tensor_contract_batched_d processes each batch independently");

    const int shape_a[2] = {2, 2};
    const int shape_b[2] = {2, 2};
    const int shape_c[2] = {2, 2};
    const double a[8] = {
        1.0, 0.0, 0.0, 1.0,
        2.0, 0.0, 0.0, 2.0
    };
    const double b[8] = {
        1.0, 2.0, 3.0, 4.0,
        5.0, 6.0, 7.0, 8.0
    };
    double c[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const int modes_a[2] = {0, 1};
    const int modes_b[2] = {1, 2};
    const int modes_c[2] = {0, 2};

    ASSERT_EQ_INT((int)fb_tensor_contract_batched_d(2,
                                                    2, shape_a, a, 4,
                                                    2, shape_b, b, 4,
                                                    2, shape_c, c, 4,
                                                    modes_a, modes_b, modes_c,
                                                    1.0, 0.0),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_contract_batched_d status");
    ASSERT_EQ_DBL(c[0], 1.0, 1e-12, "fb_tensor_contract_batched_d batch0[0]");
    ASSERT_EQ_DBL(c[1], 2.0, 1e-12, "fb_tensor_contract_batched_d batch0[1]");
    ASSERT_EQ_DBL(c[2], 3.0, 1e-12, "fb_tensor_contract_batched_d batch0[2]");
    ASSERT_EQ_DBL(c[3], 4.0, 1e-12, "fb_tensor_contract_batched_d batch0[3]");
    ASSERT_EQ_DBL(c[4], 10.0, 1e-12, "fb_tensor_contract_batched_d batch1[0]");
    ASSERT_EQ_DBL(c[5], 12.0, 1e-12, "fb_tensor_contract_batched_d batch1[1]");
    ASSERT_EQ_DBL(c[6], 14.0, 1e-12, "fb_tensor_contract_batched_d batch1[2]");
    ASSERT_EQ_DBL(c[7], 16.0, 1e-12, "fb_tensor_contract_batched_d batch1[3]");
}

int main(void) {
    reset_test_stats();
    test_fb_tensor_contract_batched_d_rejects_invalid_args();
    test_fb_tensor_contract_batched_d_processes_each_batch();
    print_test_summary("fb_tensor_contract_batched_d basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}
