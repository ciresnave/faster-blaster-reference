#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_feature_recursive_elimination_matches_univariate_ranking(void) {
    TEST_CASE("fb_feature_recursive_elimination matches the delegated univariate ranking");

    const float X[12] = {
        1.0f, 1.0f, 7.0f,
        2.0f, 2.0f, 7.0f,
        3.0f, 1.0f, 7.0f,
        4.0f, 2.0f, 7.0f
    };
    const float y[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const int expected_selected[2] = {0, 1};
    int selected[2] = {-1, -1};

    fb_status_t status = fb_feature_recursive_elimination(X, y, 4, 3, 2, selected);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_feature_recursive_elimination status");
    assert_int_array_equal(selected, expected_selected, 2, "fb_feature_recursive_elimination selected");
}

static void test_fb_feature_recursive_elimination_clamps_requested_count(void) {
    TEST_CASE("fb_feature_recursive_elimination clamps the requested count through delegation");

    const float X[12] = {
        1.0f, 1.0f, 7.0f,
        2.0f, 2.0f, 7.0f,
        3.0f, 1.0f, 7.0f,
        4.0f, 2.0f, 7.0f
    };
    const float y[4] = {1.0f, 2.0f, 3.0f, 4.0f};
    const int expected_selected[3] = {0, 1, 2};
    int selected[3] = {-1, -1, -1};

    fb_status_t status = fb_feature_recursive_elimination(X, y, 4, 3, 5, selected);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_feature_recursive_elimination clamped-count status");
    assert_int_array_equal(selected, expected_selected, 3, "fb_feature_recursive_elimination clamped-count selected");
}

static void test_fb_feature_recursive_elimination_invalid_args(void) {
    TEST_CASE("fb_feature_recursive_elimination rejects directly validated arguments");

    const float X[2] = {1.0f, 2.0f};
    const float y[2] = {1.0f, 2.0f};
    int selected[1] = {-1};

    ASSERT_EQ_INT((int)fb_feature_recursive_elimination(X, y, 2, 1, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_recursive_elimination rejects null selected indices");
    ASSERT_EQ_INT((int)fb_feature_recursive_elimination(X, y, 2, 1, 0, selected),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_recursive_elimination rejects nonpositive selection count");
    ASSERT_EQ_INT((int)fb_feature_recursive_elimination(X, y, 2, 0, 1, selected),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_feature_recursive_elimination rejects nonpositive feature count");
}

int main(void) {
    TEST_SUITE("fb_feature_recursive_elimination basic");
    reset_test_stats();

    test_fb_feature_recursive_elimination_matches_univariate_ranking();
    test_fb_feature_recursive_elimination_clamps_requested_count();
    test_fb_feature_recursive_elimination_invalid_args();

    print_test_summary("fb_feature_recursive_elimination basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}