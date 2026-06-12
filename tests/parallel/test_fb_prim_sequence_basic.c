#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_sequence_basic");

    TEST_CASE("fb_prim_sequence generates an arithmetic progression");
    float output[5] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_sequence(5, output, 1.5F, 0.5F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_sequence status");
    ASSERT_EQ_FLT(output[0], 1.5F, 1e-6F, "fb_prim_sequence out[0]");
    ASSERT_EQ_FLT(output[1], 2.0F, 1e-6F, "fb_prim_sequence out[1]");
    ASSERT_EQ_FLT(output[2], 2.5F, 1e-6F, "fb_prim_sequence out[2]");
    ASSERT_EQ_FLT(output[3], 3.0F, 1e-6F, "fb_prim_sequence out[3]");
    ASSERT_EQ_FLT(output[4], 3.5F, 1e-6F, "fb_prim_sequence out[4]");

    TEST_CASE("fb_prim_sequence invalid n = 0 and NULL output return invalid");
    status = fb_prim_sequence(0, output, 1.0F, 1.0F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_sequence n = 0 invalid");
    status = fb_prim_sequence(5, NULL, 1.0F, 1.0F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_sequence NULL output invalid");

    print_test_summary("fb_prim_sequence_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
