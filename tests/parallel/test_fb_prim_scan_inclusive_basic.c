#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_scan_inclusive_basic");

    TEST_CASE("fb_prim_scan_inclusive computes prefix sums");
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_scan_inclusive(4, input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_scan_inclusive status");
    ASSERT_EQ_FLT(output[0], 1.0F, 1e-6F, "fb_prim_scan_inclusive out[0]");
    ASSERT_EQ_FLT(output[1], 3.0F, 1e-6F, "fb_prim_scan_inclusive out[1]");
    ASSERT_EQ_FLT(output[2], 6.0F, 1e-6F, "fb_prim_scan_inclusive out[2]");
    ASSERT_EQ_FLT(output[3], 10.0F, 1e-6F, "fb_prim_scan_inclusive out[3]");

    TEST_CASE("fb_prim_scan_inclusive invalid n = 0 and NULL output return invalid");
    status = fb_prim_scan_inclusive(0, input, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_scan_inclusive n = 0 invalid");
    status = fb_prim_scan_inclusive(4, input, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_scan_inclusive NULL output invalid");

    print_test_summary("fb_prim_scan_inclusive_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
