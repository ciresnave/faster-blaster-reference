#include "sort_test_helpers.h"

int main(void) {
    TEST_SUITE("fb_sort_by_key_d_basic");

    TEST_CASE("fb_sort_by_key_d reorders values with ascending double keys");
    double keys[4] = {6.0, -3.0, 1.5, 0.25};
    double values[4] = {60.0, -30.0, 15.0, 2.5};
    fb_status_t status = fb_sort_by_key_d(4, keys, values);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_by_key_d status");
    if (!is_ascending_double(4, keys)) {
        fail_message("fb_sort_by_key_d returns error on unsorted output");
    }
    ASSERT_EQ_INT(is_ascending_double(4, keys), 1, "fb_sort_by_key_d ascending");
    ASSERT_EQ_DBL(keys[0], -3.0, 1e-12, "fb_sort_by_key_d key[0]");
    ASSERT_EQ_DBL(values[0], -30.0, 1e-12, "fb_sort_by_key_d value[0]");
    ASSERT_EQ_DBL(keys[1], 0.25, 1e-12, "fb_sort_by_key_d key[1]");
    ASSERT_EQ_DBL(values[1], 2.5, 1e-12, "fb_sort_by_key_d value[1]");
    ASSERT_EQ_DBL(keys[2], 1.5, 1e-12, "fb_sort_by_key_d key[2]");
    ASSERT_EQ_DBL(values[2], 15.0, 1e-12, "fb_sort_by_key_d value[2]");
    ASSERT_EQ_DBL(keys[3], 6.0, 1e-12, "fb_sort_by_key_d key[3]");
    ASSERT_EQ_DBL(values[3], 60.0, 1e-12, "fb_sort_by_key_d value[3]");

    TEST_CASE("fb_sort_by_key_d quick return on single element");
    double singleton_key[1] = {11.0};
    double singleton_value[1] = {110.0};
    status = fb_sort_by_key_d(1, singleton_key, singleton_value);
    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_sort_by_key_d singleton status");
    ASSERT_EQ_DBL(singleton_key[0], 11.0, 1e-12, "fb_sort_by_key_d singleton key");
    ASSERT_EQ_DBL(singleton_value[0], 110.0, 1e-12, "fb_sort_by_key_d singleton value");

    print_test_summary("fb_sort_by_key_d_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
