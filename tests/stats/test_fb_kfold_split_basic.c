#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_kfold_split_assigns_round_robin_folds(void) {
    TEST_CASE("fb_kfold_split assigns folds in round-robin order");

    const float data[7] = {0.0f, 1.0f, 2.0f, 3.0f, 4.0f, 5.0f, 6.0f};
    const int expected[7] = {0, 1, 2, 0, 1, 2, 0};
    int fold_indices[7] = {-1, -1, -1, -1, -1, -1, -1};

    fb_status_t status = fb_kfold_split(data, 7, 3, fold_indices);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_kfold_split status");
    assert_int_array_equal(fold_indices, expected, 7, "fb_kfold_split fold indices");
}

static void test_fb_kfold_split_ignores_the_data_pointer(void) {
    TEST_CASE("fb_kfold_split ignores the data pointer and only uses sample and fold counts");

    const int expected[4] = {0, 1, 0, 1};
    int fold_indices[4] = {-1, -1, -1, -1};

    fb_status_t status = fb_kfold_split(NULL, 4, 2, fold_indices);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_kfold_split null-data status");
    assert_int_array_equal(fold_indices, expected, 4, "fb_kfold_split null-data fold indices");
}

static void test_fb_kfold_split_invalid_args(void) {
    TEST_CASE("fb_kfold_split rejects invalid arguments");

    int fold_indices[2] = {0, 0};

    ASSERT_EQ_INT((int)fb_kfold_split(NULL, 2, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_kfold_split rejects null fold indices");
    ASSERT_EQ_INT((int)fb_kfold_split(NULL, 0, 2, fold_indices),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_kfold_split rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_kfold_split(NULL, 2, 0, fold_indices),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_kfold_split rejects nonpositive fold count");
}

int main(void) {
    TEST_SUITE("fb_kfold_split basic");
    reset_test_stats();

    test_fb_kfold_split_assigns_round_robin_folds();
    test_fb_kfold_split_ignores_the_data_pointer();
    test_fb_kfold_split_invalid_args();

    print_test_summary("fb_kfold_split basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}