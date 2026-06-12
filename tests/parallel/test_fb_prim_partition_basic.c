#include "fb_prim.h"
#include "test_common.h"

static int is_positive(float value) {
    return value > 0.0F;
}

int main(void) {
    TEST_SUITE("fb_prim_partition_basic");

    TEST_CASE("fb_prim_partition moves selected values to the front");
    float input[4] = {-2.0F, 5.0F, -1.0F, 3.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    int n_selected = 0;
    fb_status_t status = fb_prim_partition(4, input, output, &n_selected, is_positive);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_partition status");
    ASSERT_EQ_INT(n_selected, 2, "fb_prim_partition n_selected");
    ASSERT_EQ_FLT(output[0], 5.0F, 1e-6F, "fb_prim_partition out[0]");
    ASSERT_EQ_FLT(output[1], 3.0F, 1e-6F, "fb_prim_partition out[1]");
    ASSERT_EQ_FLT(output[2], -2.0F, 1e-6F, "fb_prim_partition out[2]");
    ASSERT_EQ_FLT(output[3], -1.0F, 1e-6F, "fb_prim_partition out[3]");

    TEST_CASE("fb_prim_partition invalid n = 0 and NULL predicate return invalid");
    status = fb_prim_partition(0, input, output, &n_selected, is_positive);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_partition n = 0 invalid");
    status = fb_prim_partition(4, input, output, &n_selected, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_partition NULL predicate invalid");

    print_test_summary("fb_prim_partition_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
