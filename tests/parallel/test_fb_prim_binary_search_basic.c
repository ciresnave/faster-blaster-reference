#include "fb_prim.h"
#include "test_common.h"

int main(void) {
    TEST_SUITE("fb_prim_binary_search_basic");

    TEST_CASE("fb_prim_binary_search reports a present value");
    float input[5] = {1.0F, 2.0F, 4.0F, 4.0F, 7.0F};
    int found = -1;
    fb_status_t status = fb_prim_binary_search(5, input, 4.0F, &found);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_binary_search status");
    ASSERT_EQ_INT(found, 1, "fb_prim_binary_search found");
    status = fb_prim_binary_search(5, input, 1.0F, &found);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_binary_search first element status");
    ASSERT_EQ_INT(found, 1, "fb_prim_binary_search first element found");

    TEST_CASE("fb_prim_binary_search reports missing values and invalid NULL found");
    status = fb_prim_binary_search(5, input, 3.0F, &found);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_prim_binary_search missing status");
    ASSERT_EQ_INT(found, 0, "fb_prim_binary_search missing found");
    status = fb_prim_binary_search(5, input, 3.0F, NULL);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_binary_search NULL found invalid");
    status = fb_prim_binary_search(0, input, 3.0F, &found);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_INVALID_ARG, "fb_prim_binary_search n = 0 invalid");

    print_test_summary("fb_prim_binary_search_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
