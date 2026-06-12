#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_decision_tree_destroy_rejects_null_model(void) {
    TEST_SUITE("fb_decision_tree_destroy basic");
    TEST_CASE("fb_decision_tree_destroy rejects null model");

    ASSERT_EQ_INT((int)fb_decision_tree_destroy(NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_decision_tree_destroy rejects null model");
}

static void test_fb_decision_tree_destroy_releases_fitted_model(void) {
    TEST_CASE("fb_decision_tree_destroy releases a fitted model");

    fb_tree_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_tree_model(&model), (int)FB_STATUS_SUCCESS, "fit simple tree model");
    ASSERT_TRUE(model != NULL, "fit_simple_tree_model returns model");
    ASSERT_EQ_INT((int)fb_decision_tree_destroy(model), (int)FB_STATUS_SUCCESS,
                  "fb_decision_tree_destroy fitted model");
}

int main(void) {
    reset_test_stats();
    test_fb_decision_tree_destroy_rejects_null_model();
    test_fb_decision_tree_destroy_releases_fitted_model();
    print_test_summary("fb_decision_tree_destroy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}