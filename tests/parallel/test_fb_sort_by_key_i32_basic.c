#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_sort_by_key_i32_basic");

    TEST_CASE("fb_sort_by_key_i32 reorders integer values by signed keys");
    int32_t keys[4] = {-2, 7, 0, -5};
    int32_t values[4] = {20, 70, 0, 50};
    fb_status_t status = fb_sort_by_key_i32(4, keys, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_by_key_i32 status");
    if (!is_ascending_i32(4, keys)) {
        fail_message("fb_sort_by_key_i32 returns error on unsorted output");
    }
    ASSERT_EQ_INT(is_ascending_i32(4, keys), 1, "fb_sort_by_key_i32 ascending");
    ASSERT_EQ_INT((int)keys[0], -5, "fb_sort_by_key_i32 key[0]");
    ASSERT_EQ_INT((int)values[0], 50, "fb_sort_by_key_i32 value[0]");
    ASSERT_EQ_INT((int)keys[1], -2, "fb_sort_by_key_i32 key[1]");
    ASSERT_EQ_INT((int)values[1], 20, "fb_sort_by_key_i32 value[1]");
    ASSERT_EQ_INT((int)keys[2], 0, "fb_sort_by_key_i32 key[2]");
    ASSERT_EQ_INT((int)values[2], 0, "fb_sort_by_key_i32 value[2]");
    ASSERT_EQ_INT((int)keys[3], 7, "fb_sort_by_key_i32 key[3]");
    ASSERT_EQ_INT((int)values[3], 70, "fb_sort_by_key_i32 value[3]");

    TEST_CASE("fb_sort_by_key_i32 quick return on single element");
    int32_t singleton_key[1] = {-9};
    int32_t singleton_value[1] = {90};
    status = fb_sort_by_key_i32(1, singleton_key, singleton_value);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_by_key_i32 singleton status");
    ASSERT_EQ_INT((int)singleton_key[0], -9, "fb_sort_by_key_i32 singleton key");
    ASSERT_EQ_INT((int)singleton_value[0], 90, "fb_sort_by_key_i32 singleton value");

    print_test_summary("fb_sort_by_key_i32_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
