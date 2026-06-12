#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_decision_tree_prune_rejects_null_model(void) {
    TEST_SUITE("fb_decision_tree_prune basic");
    TEST_CASE("fb_decision_tree_prune rejects null model");

    const float X_val[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float y_val[4] = {0.0f, 0.0f, 1.0f, 1.0f};

    ASSERT_EQ_INT((int)fb_decision_tree_prune(NULL, X_val, y_val, 4, 0.1f), (int)FB_STATUS_INVALID_ARG,
                  "fb_decision_tree_prune rejects null model");
}

static void test_fb_decision_tree_prune_accepts_request_without_changing_predictions(void) {
    TEST_CASE("fb_decision_tree_prune accepts a pruning request for a minimal tree");

    const float X_val[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float y_val[4] = {0.0f, 0.0f, 1.0f, 1.0f};
    float before[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    float after[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    fb_tree_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_tree_model(&model), (int)FB_STATUS_SUCCESS, "fit simple tree model");
    ASSERT_EQ_INT((int)fb_decision_tree_predict(X_val, model, 4, 1, before), (int)FB_STATUS_SUCCESS,
                  "pre-prune predictions");
    ASSERT_EQ_INT((int)fb_decision_tree_prune(model, X_val, y_val, 4, 0.1f), (int)FB_STATUS_SUCCESS,
                  "fb_decision_tree_prune status");
    ASSERT_EQ_INT((int)fb_decision_tree_predict(X_val, model, 4, 1, after), (int)FB_STATUS_SUCCESS,
                  "post-prune predictions");
    assert_float_array_close(after, before, 4, 1e-6f, "fb_decision_tree_prune predictions");
    ASSERT_EQ_INT((int)fb_decision_tree_destroy(model), (int)FB_STATUS_SUCCESS, "destroy pruned tree model");
}

int main(void) {
    reset_test_stats();
    test_fb_decision_tree_prune_rejects_null_model();
    test_fb_decision_tree_prune_accepts_request_without_changing_predictions();
    print_test_summary("fb_decision_tree_prune basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}