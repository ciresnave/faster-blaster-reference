#include "fb_tensor.h"
#include "test_common.h"

static void test_fb_tensor_contract_batched_rejects_invalid_args(void) {
    TEST_CASE("fb_tensor_contract_batched rejects invalid arguments");

    const int shape_a[2] = {2, 2};
    const int shape_b[2] = {2, 2};
    const int shape_c[2] = {2, 2};
    const float a[4] = {1.0f, 0.0f, 0.0f, 1.0f};
    const float b[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    float c[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    const int modes_a[2] = {0, 1};
    const int modes_b[2] = {1, 2};
    const int modes_c[2] = {0, 2};

    ASSERT_EQ_INT((int)fb_tensor_contract_batched(0,
                                                  2, shape_a, a, 4,
                                                  2, shape_b, b, 4,
                                                  2, shape_c, c, 4,
                                                  modes_a, modes_b, modes_c,
                                                  1.0f, 0.0f),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract_batched rejects nonpositive batch count");
    ASSERT_EQ_INT((int)fb_tensor_contract_batched(1,
                                                  2, shape_a, NULL, 4,
                                                  2, shape_b, b, 4,
                                                  2, shape_c, c, 4,
                                                  modes_a, modes_b, modes_c,
                                                  1.0f, 0.0f),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_tensor_contract_batched rejects null A");
}

static void test_fb_tensor_contract_batched_processes_each_batch(void) {
    TEST_CASE("fb_tensor_contract_batched processes each batch independently");

    const int shape_a[2] = {2, 2};
    const int shape_b[2] = {2, 2};
    const int shape_c[2] = {2, 2};
    const float a[8] = {
        1.0f, 0.0f, 0.0f, 1.0f,
        2.0f, 0.0f, 0.0f, 2.0f
    };
    const float b[8] = {
        1.0f, 2.0f, 3.0f, 4.0f,
        5.0f, 6.0f, 7.0f, 8.0f
    };
    float c[8] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    const int modes_a[2] = {0, 1};
    const int modes_b[2] = {1, 2};
    const int modes_c[2] = {0, 2};

    ASSERT_EQ_INT((int)fb_tensor_contract_batched(2,
                                                  2, shape_a, a, 4,
                                                  2, shape_b, b, 4,
                                                  2, shape_c, c, 4,
                                                  modes_a, modes_b, modes_c,
                                                  1.0f, 0.0f),
                  (int)FB_STATUS_SUCCESS,
                  "fb_tensor_contract_batched status");
    ASSERT_EQ_FLT(c[0], 1.0f, 1e-6f, "fb_tensor_contract_batched batch0[0]");
    ASSERT_EQ_FLT(c[1], 2.0f, 1e-6f, "fb_tensor_contract_batched batch0[1]");
    ASSERT_EQ_FLT(c[2], 3.0f, 1e-6f, "fb_tensor_contract_batched batch0[2]");
    ASSERT_EQ_FLT(c[3], 4.0f, 1e-6f, "fb_tensor_contract_batched batch0[3]");
    ASSERT_EQ_FLT(c[4], 10.0f, 1e-6f, "fb_tensor_contract_batched batch1[0]");
    ASSERT_EQ_FLT(c[5], 12.0f, 1e-6f, "fb_tensor_contract_batched batch1[1]");
    ASSERT_EQ_FLT(c[6], 14.0f, 1e-6f, "fb_tensor_contract_batched batch1[2]");
    ASSERT_EQ_FLT(c[7], 16.0f, 1e-6f, "fb_tensor_contract_batched batch1[3]");
}

int main(void) {
    TEST_SUITE("fb_tensor_contract_batched basic");
    reset_test_stats();

    test_fb_tensor_contract_batched_rejects_invalid_args();
    test_fb_tensor_contract_batched_processes_each_batch();

    print_test_summary("fb_tensor_contract_batched basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}