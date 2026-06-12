#include "fb_prim.h"
#include "test_common.h"

static int is_positive_count(float value) {
    return value > 0.0F;
}

int main(void) {
    TEST_SUITE("fb_prim_count_if_basic");

    TEST_CASE("fb_prim_count_if counts values satisfying the predicate");
    float input[5] = {-2.0F, 5.0F, -1.0F, 3.0F, 4.0F};
    int count = 0;
    fb_status_t status = fb_prim_count_if(5, input, &count, is_positive_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_count_if status");
    ASSERT_EQ_INT(count, 3, "fb_prim_count_if count");
    input[1] = -5.0F;
    input[3] = -3.0F;
    input[4] = -4.0F;
    status = fb_prim_count_if(5, input, &count, is_positive_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_count_if zero status");
    ASSERT_EQ_INT(count, 0, "fb_prim_count_if zero count");

    TEST_CASE("fb_prim_count_if invalid n = 0 and NULL predicate return invalid");
    status = fb_prim_count_if(0, input, &count, is_positive_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_count_if n = 0 invalid");
    status = fb_prim_count_if(5, input, &count, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_count_if NULL predicate invalid");
    status = fb_prim_count_if(5, NULL, &count, is_positive_count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_count_if NULL input invalid");

    print_test_summary("fb_prim_count_if_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
