#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_decision_tree_feature_importance_marks_split_feature(void) {
    TEST_CASE("fb_decision_tree_feature_importance marks the split feature");

    const float expected[1] = {1.0f};
    float importances[1] = {0.0f};
    fb_tree_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_tree_model(&model), (int)FB_STATUS_SUCCESS, "fit simple tree model");
    ASSERT_EQ_INT((int)fb_decision_tree_feature_importance(model, importances, 1), (int)FB_STATUS_SUCCESS, "fb_decision_tree_feature_importance status");
    assert_float_array_close(importances, expected, 1, 1e-6f, "fb_decision_tree_feature_importance output");
    ASSERT_EQ_INT((int)fb_decision_tree_destroy(model), (int)FB_STATUS_SUCCESS, "destroy feature-importance tree model");
}

static void test_fb_decision_tree_feature_importance_invalid_args(void) {
    TEST_CASE("fb_decision_tree_feature_importance rejects invalid arguments");

    fb_tree_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_tree_model(&model), (int)FB_STATUS_SUCCESS, "fit simple tree model");
    ASSERT_EQ_INT((int)fb_decision_tree_feature_importance(model, NULL, 1), (int)FB_STATUS_INVALID_ARG, "fb_decision_tree_feature_importance rejects null output");
    ASSERT_EQ_INT((int)fb_decision_tree_destroy(model), (int)FB_STATUS_SUCCESS, "destroy invalid-feature-importance tree model");
}

int main(void) {
    TEST_SUITE("fb_decision_tree_feature_importance basic");
    reset_test_stats();

    test_fb_decision_tree_feature_importance_marks_split_feature();
    test_fb_decision_tree_feature_importance_invalid_args();

    print_test_summary("fb_decision_tree_feature_importance basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}