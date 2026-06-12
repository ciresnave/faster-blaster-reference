#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_sort_u64_basic");

    TEST_CASE("fb_sort_u64 orders mixed keys including a 64-bit value");
    uint64_t keys[6] = {3ULL, 1099511627776ULL, 7ULL, 0ULL, 7ULL, 5ULL};
    fb_status_t status = fb_sort_u64(6, keys);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_u64 status");
    if (!is_ascending_u64(6, keys)) {
        fail_message("fb_sort_u64 returns error on unsorted output");
    }
    ASSERT_EQ_INT(is_ascending_u64(6, keys), 1, "fb_sort_u64 ascending");
    ASSERT_EQ_INT((int)keys[0], 0, "fb_sort_u64 first key");
    ASSERT_EQ_INT((int)keys[1], 3, "fb_sort_u64 second key");
    ASSERT_EQ_INT((int)keys[2], 5, "fb_sort_u64 third key");
    ASSERT_EQ_INT((int)keys[3], 7, "fb_sort_u64 first duplicate key");
    ASSERT_EQ_INT((int)keys[4], 7, "fb_sort_u64 second duplicate key");
    ASSERT_TRUE(keys[5] == 1099511627776ULL, "fb_sort_u64 preserves large key");

    TEST_CASE("fb_sort_u64 quick return on single element");
    uint64_t singleton[1] = {99ULL};
    status = fb_sort_u64(1, singleton);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_u64 singleton status");
    ASSERT_EQ_INT((int)singleton[0], 99, "fb_sort_u64 singleton preserved");

    print_test_summary("fb_sort_u64_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
