#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_min_max_numeric_case(void) {
    TEST_CASE("fb_stats_min_max finds extrema in unsorted data");

    float data[5] = {3.0F, 1.0F, 4.0F, 1.0F, 5.0F};
    float min_value = 0.0F;
    float max_value = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_min_max(data, 5, &min_value, &max_value), (int)FB_STATUS_SUCCESS,
                  "fb_stats_min_max numeric status");
    ASSERT_EQ_FLT(min_value, 1.0F, 1e-6F, "fb_stats_min_max minimum");
    ASSERT_EQ_FLT(max_value, 5.0F, 1e-6F, "fb_stats_min_max maximum");
}

static void test_fb_stats_min_max_single_value(void) {
    TEST_CASE("fb_stats_min_max preserves a singleton range");

    float data[1] = {-2.25F};
    float min_value = 0.0F;
    float max_value = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_min_max(data, 1, &min_value, &max_value), (int)FB_STATUS_SUCCESS,
                  "fb_stats_min_max singleton status");
    ASSERT_EQ_FLT(min_value, -2.25F, 1e-6F, "fb_stats_min_max singleton minimum");
    ASSERT_EQ_FLT(max_value, -2.25F, 1e-6F, "fb_stats_min_max singleton maximum");
}

static void test_fb_stats_min_max_invalid_args(void) {
    TEST_CASE("fb_stats_min_max rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float min_value = 0.0F;
    float max_value = 0.0F;

    ASSERT_EQ_INT((int)fb_stats_min_max(NULL, 2, &min_value, &max_value), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_min_max rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_min_max(data, 0, &min_value, &max_value), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_min_max rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_min_max(data, 2, NULL, &max_value), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_min_max rejects NULL minimum");
    ASSERT_EQ_INT((int)fb_stats_min_max(data, 2, &min_value, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_min_max rejects NULL maximum");
}

int main(void) {
    TEST_SUITE("fb_stats_min_max_basic");
    test_fb_stats_min_max_numeric_case();
    test_fb_stats_min_max_single_value();
    test_fb_stats_min_max_invalid_args();
    print_test_summary("fb_stats_min_max_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
