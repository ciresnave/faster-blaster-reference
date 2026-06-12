#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_feature_variance_threshold_selects_features_at_or_above_threshold(void) {
    TEST_CASE("fb_feature_variance_threshold selects features at or above the threshold");

    const float data[12] = {
        5.0f, 1.0f, 0.0f,
        5.0f, 2.0f, 0.0f,
        5.0f, 3.0f, 10.0f,
        5.0f, 4.0f, 10.0f
    };
    const int expected[2] = {1, 2};
    int selected[3] = {-1, -1, -1};
    int n_selected = -1;

    fb_status_t status = fb_feature_variance_threshold(data, 4, 3, 1.0f, selected, &n_selected);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_feature_variance_threshold status");
    ASSERT_EQ_INT(n_selected, 2, "fb_feature_variance_threshold selected count");
    assert_int_array_equal(selected, expected, 2, "fb_feature_variance_threshold selected");
}

static void test_fb_feature_variance_threshold_applies_population_variance_cutoff(void) {
    TEST_CASE("fb_feature_variance_threshold uses the population variance cutoff");

    const float data[12] = {
        5.0f, 1.0f, 0.0f,
        5.0f, 2.0f, 0.0f,
        5.0f, 3.0f, 10.0f,
        5.0f, 4.0f, 10.0f
    };
    const int expected[1] = {2};
    int selected[3] = {-1, -1, -1};
    int n_selected = -1;

    fb_status_t status = fb_feature_variance_threshold(data, 4, 3, 20.0f, selected, &n_selected);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_feature_variance_threshold high-threshold status");
    ASSERT_EQ_INT(n_selected, 1, "fb_feature_variance_threshold high-threshold selected count");
    assert_int_array_equal(selected, expected, 1, "fb_feature_variance_threshold high-threshold selected");
}

static void test_fb_feature_variance_threshold_invalid_args(void) {
    TEST_CASE("fb_feature_variance_threshold rejects invalid arguments");

    const float data[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    int selected[2] = {0, 0};
    int n_selected = 0;

    ASSERT_EQ_INT((int)fb_feature_variance_threshold(NULL, 2, 2, 0.0f, selected, &n_selected),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_variance_threshold rejects null data");
    ASSERT_EQ_INT((int)fb_feature_variance_threshold(data, 2, 2, 0.0f, NULL, &n_selected),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_variance_threshold rejects null selected indices");
    ASSERT_EQ_INT((int)fb_feature_variance_threshold(data, 2, 2, 0.0f, selected, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_variance_threshold rejects null selected count");
    ASSERT_EQ_INT((int)fb_feature_variance_threshold(data, 0, 2, 0.0f, selected, &n_selected),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_variance_threshold rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_feature_variance_threshold(data, 2, 0, 0.0f, selected, &n_selected),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_variance_threshold rejects nonpositive feature count");
}

int main(void) {
    TEST_SUITE("fb_feature_variance_threshold basic");
    reset_test_stats();

    test_fb_feature_variance_threshold_selects_features_at_or_above_threshold();
    test_fb_feature_variance_threshold_applies_population_variance_cutoff();
    test_fb_feature_variance_threshold_invalid_args();

    print_test_summary("fb_feature_variance_threshold basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}