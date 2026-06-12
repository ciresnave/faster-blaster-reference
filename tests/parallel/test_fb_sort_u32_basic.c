#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_sort_u32_basic");

    TEST_CASE("fb_sort_u32 orders duplicates and a large key");
    uint32_t keys[8] = {9U, 1U, 4U, 4U, 0U, 7U, 2U, UINT32_MAX};
    fb_status_t status = fb_sort_u32(8, keys);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_u32 status");
    if (!is_ascending_u32(8, keys)) {
        fail_message("fb_sort_u32 returns error on unsorted output");
    }
    ASSERT_EQ_INT(is_ascending_u32(8, keys), 1, "fb_sort_u32 ascending");
    ASSERT_EQ_INT((int)keys[0], 0, "fb_sort_u32 first key");
    ASSERT_EQ_INT((int)keys[1], 1, "fb_sort_u32 second key");
    ASSERT_EQ_INT((int)keys[2], 2, "fb_sort_u32 third key");
    ASSERT_EQ_INT((int)keys[3], 4, "fb_sort_u32 first duplicate key");
    ASSERT_EQ_INT((int)keys[4], 4, "fb_sort_u32 second duplicate key");
    ASSERT_TRUE(keys[7] == UINT32_MAX, "fb_sort_u32 preserves max key");

    TEST_CASE("fb_sort_u32 quick return on single element");
    uint32_t singleton[1] = {42U};
    status = fb_sort_u32(1, singleton);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_u32 singleton status");
    ASSERT_EQ_INT((int)singleton[0], 42, "fb_sort_u32 singleton preserved");

    print_test_summary("fb_sort_u32_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
