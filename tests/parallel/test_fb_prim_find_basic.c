#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_find_basic");

    TEST_CASE("fb_prim_find returns the first matching index");
    float input[4] = {2.0F, 5.0F, 7.0F, 5.0F};
    int idx = -2;
    fb_status_t status = fb_prim_find(4, input, 7.0F, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_find status");
    ASSERT_EQ_INT(idx, 2, "fb_prim_find idx");
    status = fb_prim_find(4, input, 5.0F, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_find duplicate status");
    ASSERT_EQ_INT(idx, 1, "fb_prim_find first duplicate idx");

    TEST_CASE("fb_prim_find returns -1 when absent and invalid n = 0 is rejected");
    status = fb_prim_find(4, input, 8.0F, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_find absent status");
    ASSERT_EQ_INT(idx, -1, "fb_prim_find absent idx");
    status = fb_prim_find(0, input, 7.0F, &idx);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_find n = 0 invalid");
    status = fb_prim_find(4, input, 7.0F, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_find NULL idx invalid");

    print_test_summary("fb_prim_find_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
