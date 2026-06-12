#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_scan_exclusive_basic");

    TEST_CASE("fb_prim_scan_exclusive uses the provided initial value");
    float input[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    float output[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_scan_exclusive(4, input, output, -2.0F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_scan_exclusive status");
    ASSERT_EQ_FLT(output[0], -2.0F, 1e-6F, "fb_prim_scan_exclusive out[0]");
    ASSERT_EQ_FLT(output[1], -1.0F, 1e-6F, "fb_prim_scan_exclusive out[1]");
    ASSERT_EQ_FLT(output[2], 1.0F, 1e-6F, "fb_prim_scan_exclusive out[2]");
    ASSERT_EQ_FLT(output[3], 4.0F, 1e-6F, "fb_prim_scan_exclusive out[3]");

    TEST_CASE("fb_prim_scan_exclusive invalid n = 0 and NULL input return invalid");
    status = fb_prim_scan_exclusive(0, input, output, 0.0F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_scan_exclusive n = 0 invalid");
    status = fb_prim_scan_exclusive(4, NULL, output, 0.0F);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_scan_exclusive NULL input invalid");

    print_test_summary("fb_prim_scan_exclusive_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
