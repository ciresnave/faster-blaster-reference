#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_count_basic");

    TEST_CASE("fb_prim_count counts matching target values");
    float input[5] = {1.0F, 2.0F, 1.0F, 3.0F, 1.0F};
    int count = 0;
    fb_status_t status = fb_prim_count(5, input, 1.0F, &count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_count status");
    ASSERT_EQ_INT(count, 3, "fb_prim_count count");
    status = fb_prim_count(5, input, 9.0F, &count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_count absent status");
    ASSERT_EQ_INT(count, 0, "fb_prim_count absent count");

    TEST_CASE("fb_prim_count invalid n = 0 and NULL count return invalid");
    status = fb_prim_count(0, input, 1.0F, &count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_count n = 0 invalid");
    status = fb_prim_count(5, input, 1.0F, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_count NULL count invalid");
    status = fb_prim_count(5, NULL, 1.0F, &count);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_count NULL input invalid");

    print_test_summary("fb_prim_count_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
