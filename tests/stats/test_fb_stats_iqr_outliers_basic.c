#include "fb_stats.h"
#include "test_common.h"

static void test_fb_stats_iqr_outliers_numeric_case(void) {
    TEST_CASE("fb_stats_iqr_outliers flags points beyond the IQR fence");

    float data[5] = {1.0F, 2.0F, 2.0F, 3.0F, 100.0F};
    int flags[5] = {0, 0, 0, 0, 0};

    ASSERT_EQ_INT((int)fb_stats_iqr_outliers(data, 5, 1.5F, flags), (int)FB_STATUS_SUCCESS,
                  "fb_stats_iqr_outliers numeric status");
    ASSERT_EQ_INT(flags[0], 0, "fb_stats_iqr_outliers first point");
    ASSERT_EQ_INT(flags[1], 0, "fb_stats_iqr_outliers second point");
    ASSERT_EQ_INT(flags[2], 0, "fb_stats_iqr_outliers third point");
    ASSERT_EQ_INT(flags[3], 0, "fb_stats_iqr_outliers fourth point");
    ASSERT_EQ_INT(flags[4], 1, "fb_stats_iqr_outliers outlier point");
}

static void test_fb_stats_iqr_outliers_single_value_boundary(void) {
    TEST_CASE("fb_stats_iqr_outliers handles a single value");

    float data[1] = {7.0F};
    int flags[1] = {1};

    ASSERT_EQ_INT((int)fb_stats_iqr_outliers(data, 1, 1.5F, flags), (int)FB_STATUS_SUCCESS,
                  "fb_stats_iqr_outliers single-value status");
    ASSERT_EQ_INT(flags[0], 0, "fb_stats_iqr_outliers single-value flag");
}

static void test_fb_stats_iqr_outliers_invalid_args(void) {
    TEST_CASE("fb_stats_iqr_outliers rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    int flags[2] = {0, 0};

    ASSERT_EQ_INT((int)fb_stats_iqr_outliers(NULL, 2, 1.5F, flags), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_iqr_outliers rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_iqr_outliers(data, 2, 1.5F, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_iqr_outliers rejects NULL flags");
    ASSERT_EQ_INT((int)fb_stats_iqr_outliers(data, 0, 1.5F, flags), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_iqr_outliers rejects nonpositive length");
    ASSERT_EQ_INT((int)fb_stats_iqr_outliers(data, 2, -1.0F, flags), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_iqr_outliers rejects negative factor");
}

int main(void) {
    TEST_SUITE("fb_stats_iqr_outliers_basic");
    test_fb_stats_iqr_outliers_numeric_case();
    test_fb_stats_iqr_outliers_single_value_boundary();
    test_fb_stats_iqr_outliers_invalid_args();
    print_test_summary("fb_stats_iqr_outliers_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
