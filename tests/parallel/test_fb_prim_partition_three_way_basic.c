#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_partition_three_way_basic");

    TEST_CASE("fb_prim_partition_three_way groups values around the pivot");
    float input[6] = {3.0F, 1.0F, 2.0F, 2.0F, 4.0F, 2.0F};
    float output[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    int n_less = 0;
    int n_equal = 0;
    fb_status_t status = fb_prim_partition_three_way(6, input, output, 2.0F, &n_less, &n_equal);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_partition_three_way status");
    ASSERT_EQ_INT(n_less, 1, "fb_prim_partition_three_way n_less");
    ASSERT_EQ_INT(n_equal, 3, "fb_prim_partition_three_way n_equal");
    ASSERT_EQ_FLT(output[0], 1.0F, 1e-6F, "fb_prim_partition_three_way out[0]");
    ASSERT_EQ_FLT(output[1], 2.0F, 1e-6F, "fb_prim_partition_three_way out[1]");
    ASSERT_EQ_FLT(output[2], 2.0F, 1e-6F, "fb_prim_partition_three_way out[2]");
    ASSERT_EQ_FLT(output[3], 2.0F, 1e-6F, "fb_prim_partition_three_way out[3]");
    ASSERT_EQ_FLT(output[4], 3.0F, 1e-6F, "fb_prim_partition_three_way out[4]");
    ASSERT_EQ_FLT(output[5], 4.0F, 1e-6F, "fb_prim_partition_three_way out[5]");

    TEST_CASE("fb_prim_partition_three_way invalid n = 0 and NULL output return invalid");
    status = fb_prim_partition_three_way(0, input, output, 2.0F, &n_less, &n_equal);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_partition_three_way n = 0 invalid");
    status = fb_prim_partition_three_way(6, input, NULL, 2.0F, &n_less, &n_equal);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_partition_three_way NULL output invalid");

    print_test_summary("fb_prim_partition_three_way_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
