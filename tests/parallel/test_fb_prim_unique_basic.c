#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_unique_basic");

    TEST_CASE("fb_prim_unique removes repeated adjacent values");
    float input[6] = {1.0F, 1.0F, 2.0F, 2.0F, 4.0F, 4.0F};
    float output[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    int out_n = -1;
    fb_status_t status = fb_prim_unique(6, input, output, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_unique status");
    ASSERT_EQ_INT(out_n, 3, "fb_prim_unique count");
    ASSERT_EQ_FLT(output[0], 1.0F, 1e-6F, "fb_prim_unique out[0]");
    ASSERT_EQ_FLT(output[1], 2.0F, 1e-6F, "fb_prim_unique out[1]");
    ASSERT_EQ_FLT(output[2], 4.0F, 1e-6F, "fb_prim_unique out[2]");

    TEST_CASE("fb_prim_unique invalid n = 0 and NULL out_n return invalid");
    status = fb_prim_unique(0, input, output, &out_n);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_unique n = 0 invalid");
    status = fb_prim_unique(6, input, output, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_unique NULL out_n invalid");

    print_test_summary("fb_prim_unique_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
