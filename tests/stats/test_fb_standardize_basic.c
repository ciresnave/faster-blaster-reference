#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_standardize_matches_unit_variance_zscores(void) {
    TEST_CASE("fb_standardize standardizes a simple three-point sample");

    const float data[3] = {1.0f, 2.0f, 3.0f};
    const float expected[3] = {-1.0f, 0.0f, 1.0f};
    float output[3] = {0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_standardize(data, 3, output);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_standardize status");
    assert_float_array_close(output, expected, 3, 1e-6f, "fb_standardize output");
}

static void test_fb_standardize_invalid_args(void) {
    TEST_CASE("fb_standardize rejects invalid arguments");

    const float data[3] = {1.0f, 2.0f, 3.0f};

    ASSERT_EQ_INT((int)fb_standardize(data, 3, NULL), (int)FB_STATUS_INVALID_ARG, "fb_standardize rejects null output");
}

int main(void) {
    TEST_SUITE("fb_standardize basic");
    reset_test_stats();

    test_fb_standardize_matches_unit_variance_zscores();
    test_fb_standardize_invalid_args();

    print_test_summary("fb_standardize basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}