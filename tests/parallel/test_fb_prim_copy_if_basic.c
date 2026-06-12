#include "fb_prim.h"
#include "test_common.h"

static int is_positive_copy(float value) {
    return value > 0.0F;
}

int main(void) {
    TEST_SUITE("fb_prim_copy_if_basic");

    TEST_CASE("fb_prim_copy_if copies only selected values");
    float input[4] = {-2.0F, 5.0F, -1.0F, 3.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    int out_n = 0;
    fb_status_t status = fb_prim_copy_if(4, input, output, &out_n, is_positive_copy);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_copy_if status");
    ASSERT_EQ_INT(out_n, 2, "fb_prim_copy_if out_n");
    ASSERT_EQ_FLT(output[0], 5.0F, 1e-6F, "fb_prim_copy_if out[0]");
    ASSERT_EQ_FLT(output[1], 3.0F, 1e-6F, "fb_prim_copy_if out[1]");

    TEST_CASE("fb_prim_copy_if invalid n = 0 and NULL predicate return invalid");
    status = fb_prim_copy_if(0, input, output, &out_n, is_positive_copy);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_copy_if n = 0 invalid");
    status = fb_prim_copy_if(4, input, output, &out_n, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_copy_if NULL predicate invalid");

    print_test_summary("fb_prim_copy_if_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
