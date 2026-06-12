#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_scan_by_key_basic");

    TEST_CASE("fb_prim_scan_by_key restarts accumulation on key changes");
    int keys[6] = {1, 1, 2, 2, 2, 4};
    float values[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
    float output[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
    fb_status_t status = fb_prim_scan_by_key(6, keys, values, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_scan_by_key status");
    ASSERT_EQ_FLT(output[0], 1.0F, 1e-6F, "fb_prim_scan_by_key out[0]");
    ASSERT_EQ_FLT(output[1], 3.0F, 1e-6F, "fb_prim_scan_by_key out[1]");
    ASSERT_EQ_FLT(output[2], 3.0F, 1e-6F, "fb_prim_scan_by_key out[2]");
    ASSERT_EQ_FLT(output[3], 7.0F, 1e-6F, "fb_prim_scan_by_key out[3]");
    ASSERT_EQ_FLT(output[4], 12.0F, 1e-6F, "fb_prim_scan_by_key out[4]");
    ASSERT_EQ_FLT(output[5], 6.0F, 1e-6F, "fb_prim_scan_by_key out[5]");

    TEST_CASE("fb_prim_scan_by_key invalid n = 0 and NULL values return invalid");
    status = fb_prim_scan_by_key(0, keys, values, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_scan_by_key n = 0 invalid");
    status = fb_prim_scan_by_key(6, keys, NULL, output);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_scan_by_key NULL values invalid");

    print_test_summary("fb_prim_scan_by_key_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
