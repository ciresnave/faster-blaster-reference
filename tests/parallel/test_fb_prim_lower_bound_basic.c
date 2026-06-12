#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_lower_bound_basic");

    TEST_CASE("fb_prim_lower_bound returns the first index not less than target");
    float input[5] = {1.0F, 2.0F, 4.0F, 4.0F, 7.0F};
    int idx = -1;
    fb_status_t status = fb_prim_lower_bound(5, input, 4.0F, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_lower_bound status");
    ASSERT_EQ_INT(idx, 2, "fb_prim_lower_bound idx for duplicate value");
    status = fb_prim_lower_bound(5, input, 0.0F, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_lower_bound front status");
    ASSERT_EQ_INT(idx, 0, "fb_prim_lower_bound front idx");

    TEST_CASE("fb_prim_lower_bound handles gaps and invalid NULL idx");
    status = fb_prim_lower_bound(5, input, 5.0F, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_lower_bound gap status");
    ASSERT_EQ_INT(idx, 4, "fb_prim_lower_bound gap idx");
    status = fb_prim_lower_bound(5, input, 5.0F, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_lower_bound NULL idx invalid");
    status = fb_prim_lower_bound(5, NULL, 5.0F, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_lower_bound NULL input invalid");

    print_test_summary("fb_prim_lower_bound_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
