#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_feature_univariate_selection_ranks_by_absolute_correlation(void) {
    TEST_CASE("fb_feature_univariate_selection ranks by absolute correlation");

    const float X[12] = {
        1.0f, 1.0f, 7.0f,
        2.0f, 2.0f, 7.0f,
        3.0f, 1.0f, 7.0f,
        4.0f, 2.0f, 7.0f
    };
    const float y[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const int expected_selected[2] = {0, 1};
    int selected[2] = {-1, -1};
    float scores[3] = {0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_feature_univariate_selection(X, y, 4, 3, 2, selected, scores);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_feature_univariate_selection status");
    assert_int_array_equal(selected, expected_selected, 2, "fb_feature_univariate_selection selected");
    ASSERT_EQ_FLT(scores[0], 1.0f, 1e-6f, "fb_feature_univariate_selection score[0]");
    ASSERT_EQ_FLT(scores[1], 0.4472136f, 1e-5f, "fb_feature_univariate_selection score[1]");
    ASSERT_EQ_FLT(scores[2], 0.0f, 1e-6f, "fb_feature_univariate_selection score[2]");
}

static void test_fb_feature_univariate_selection_clamps_k_to_feature_count(void) {
    TEST_CASE("fb_feature_univariate_selection clamps k to the feature count");

    const float X[12] = {
        1.0f, 1.0f, 7.0f,
        2.0f, 2.0f, 7.0f,
        3.0f, 1.0f, 7.0f,
        4.0f, 2.0f, 7.0f
    };
    const float y[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const int expected_selected[3] = {0, 1, 2};
    int selected[3] = {-1, -1, -1};
    float scores[3] = {0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_feature_univariate_selection(X, y, 4, 3, 5, selected, scores);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_feature_univariate_selection clamped-k status");
    assert_int_array_equal(selected, expected_selected, 3, "fb_feature_univariate_selection clamped-k selected");
}

static void test_fb_feature_univariate_selection_invalid_args(void) {
    TEST_CASE("fb_feature_univariate_selection rejects invalid arguments");

    const float X[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const float y[2] = {1.0f, 2.0f};
    int selected[2] = {0, 0};
    float scores[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_feature_univariate_selection(NULL, y, 2, 2, 1, selected, scores),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_univariate_selection rejects null X");
    ASSERT_EQ_INT((int)fb_feature_univariate_selection(X, NULL, 2, 2, 1, selected, scores),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_univariate_selection rejects null y");
    ASSERT_EQ_INT((int)fb_feature_univariate_selection(X, y, 2, 2, 1, NULL, scores),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_univariate_selection rejects null selected indices");
    ASSERT_EQ_INT((int)fb_feature_univariate_selection(X, y, 2, 2, 1, selected, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_univariate_selection rejects null scores");
    ASSERT_EQ_INT((int)fb_feature_univariate_selection(X, y, 0, 2, 1, selected, scores),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_univariate_selection rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_feature_univariate_selection(X, y, 2, 0, 1, selected, scores),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_univariate_selection rejects nonpositive feature count");
}

int main(void) {
    TEST_SUITE("fb_feature_univariate_selection basic");
    reset_test_stats();

    test_fb_feature_univariate_selection_ranks_by_absolute_correlation();
    test_fb_feature_univariate_selection_clamps_k_to_feature_count();
    test_fb_feature_univariate_selection_invalid_args();

    print_test_summary("fb_feature_univariate_selection basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}