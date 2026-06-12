#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_sort_by_key_u32_basic");

    TEST_CASE("fb_sort_by_key_u32 reorders integer values by unsigned keys");
    uint32_t keys[4] = {8U, 1U, 5U, 3U};
    uint32_t values[4] = {80U, 10U, 50U, 30U};
    fb_status_t status = fb_sort_by_key_u32(4, keys, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_by_key_u32 status");
    if (!is_ascending_u32(4, keys)) {
        fail_message("fb_sort_by_key_u32 returns error on unsorted output");
    }
    ASSERT_EQ_INT(is_ascending_u32(4, keys), 1, "fb_sort_by_key_u32 ascending");
    ASSERT_EQ_INT((int)keys[0], 1, "fb_sort_by_key_u32 key[0]");
    ASSERT_EQ_INT((int)values[0], 10, "fb_sort_by_key_u32 value[0]");
    ASSERT_EQ_INT((int)keys[1], 3, "fb_sort_by_key_u32 key[1]");
    ASSERT_EQ_INT((int)values[1], 30, "fb_sort_by_key_u32 value[1]");
    ASSERT_EQ_INT((int)keys[2], 5, "fb_sort_by_key_u32 key[2]");
    ASSERT_EQ_INT((int)values[2], 50, "fb_sort_by_key_u32 value[2]");
    ASSERT_EQ_INT((int)keys[3], 8, "fb_sort_by_key_u32 key[3]");
    ASSERT_EQ_INT((int)values[3], 80, "fb_sort_by_key_u32 value[3]");

    TEST_CASE("fb_sort_by_key_u32 quick return on single element");
    uint32_t singleton_key[1] = {13U};
    uint32_t singleton_value[1] = {130U};
    status = fb_sort_by_key_u32(1, singleton_key, singleton_value);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_by_key_u32 singleton status");
    ASSERT_EQ_INT((int)singleton_key[0], 13, "fb_sort_by_key_u32 singleton key");
    ASSERT_EQ_INT((int)singleton_value[0], 130, "fb_sort_by_key_u32 singleton value");

    print_test_summary("fb_sort_by_key_u32_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
