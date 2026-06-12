#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_mismatch_basic");

    TEST_CASE("fb_prim_mismatch reports the first differing index");
    float a[3] = {1.0F, 2.0F, 3.0F};
    float b[3] = {1.0F, 4.0F, 3.0F};
    float c[3] = {9.0F, 2.0F, 3.0F};
    int idx = -1;
    fb_status_t status = fb_prim_mismatch(3, a, b, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_mismatch status");
    ASSERT_EQ_INT(idx, 1, "fb_prim_mismatch idx");
    status = fb_prim_mismatch(3, a, c, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_mismatch front status");
    ASSERT_EQ_INT(idx, 0, "fb_prim_mismatch front idx");

    TEST_CASE("fb_prim_mismatch returns n when equal and rejects NULL idx");
    status = fb_prim_mismatch(3, a, a, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_mismatch equal status");
    ASSERT_EQ_INT(idx, 3, "fb_prim_mismatch equal idx");
    status = fb_prim_mismatch(3, a, a, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_mismatch NULL idx invalid");
    status = fb_prim_mismatch(0, a, a, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_mismatch n = 0 invalid");

    print_test_summary("fb_prim_mismatch_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
