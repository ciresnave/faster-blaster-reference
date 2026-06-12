#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_sort_by_key_s_basic");

    TEST_CASE("fb_sort_by_key_s reorders values with ascending float keys");
    float keys[4] = {3.5F, -1.0F, 2.25F, 0.5F};
    float values[4] = {35.0F, -10.0F, 22.0F, 5.0F};
    fb_status_t status = fb_sort_by_key_s(4, keys, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_by_key_s status");
    if (!is_ascending_float(4, keys)) {
        fail_message("fb_sort_by_key_s returns error on unsorted output");
    }
    ASSERT_EQ_INT(is_ascending_float(4, keys), 1, "fb_sort_by_key_s ascending");
    ASSERT_EQ_FLT(keys[0], -1.0F, 1e-6F, "fb_sort_by_key_s key[0]");
    ASSERT_EQ_FLT(values[0], -10.0F, 1e-6F, "fb_sort_by_key_s value[0]");
    ASSERT_EQ_FLT(keys[1], 0.5F, 1e-6F, "fb_sort_by_key_s key[1]");
    ASSERT_EQ_FLT(values[1], 5.0F, 1e-6F, "fb_sort_by_key_s value[1]");
    ASSERT_EQ_FLT(keys[2], 2.25F, 1e-6F, "fb_sort_by_key_s key[2]");
    ASSERT_EQ_FLT(values[2], 22.0F, 1e-6F, "fb_sort_by_key_s value[2]");
    ASSERT_EQ_FLT(keys[3], 3.5F, 1e-6F, "fb_sort_by_key_s key[3]");
    ASSERT_EQ_FLT(values[3], 35.0F, 1e-6F, "fb_sort_by_key_s value[3]");

    TEST_CASE("fb_sort_by_key_s quick return on single element");
    float singleton_key[1] = {8.0F};
    float singleton_value[1] = {80.0F};
    status = fb_sort_by_key_s(1, singleton_key, singleton_value);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_by_key_s singleton status");
    ASSERT_EQ_FLT(singleton_key[0], 8.0F, 1e-6F, "fb_sort_by_key_s singleton key");
    ASSERT_EQ_FLT(singleton_value[0], 80.0F, 1e-6F, "fb_sort_by_key_s singleton value");

    print_test_summary("fb_sort_by_key_s_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
