#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_equal_basic");

    TEST_CASE("fb_prim_equal reports identical arrays");
    float a[3] = {1.0F, 2.0F, 3.0F};
    float b[3] = {1.0F, 2.0F, 3.0F};
    int result = -1;
    fb_status_t status = fb_prim_equal(3, a, b, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_equal status");
    ASSERT_EQ_INT(result, 1, "fb_prim_equal equal result");
    status = fb_prim_equal(3, b, a, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_equal reversed status");
    ASSERT_EQ_INT(result, 1, "fb_prim_equal reversed result");

    TEST_CASE("fb_prim_equal reports mismatches and rejects NULL result");
    b[2] = 4.0F;
    status = fb_prim_equal(3, a, b, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_equal mismatch status");
    ASSERT_EQ_INT(result, 0, "fb_prim_equal mismatch result");
    status = fb_prim_equal(3, a, b, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_equal NULL result invalid");
    status = fb_prim_equal(0, a, b, &result);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_equal n = 0 invalid");

    print_test_summary("fb_prim_equal_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
