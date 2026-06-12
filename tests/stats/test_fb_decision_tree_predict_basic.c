#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_decision_tree_predict_applies_shallow_split(void) {
    TEST_CASE("fb_decision_tree_predict applies the fitted shallow split");

    const float X[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float expected[4] = {0.0f, 0.0f, 1.0f, 1.0f};
    float predictions[4] = {0.0f, 0.0f, 0.0f, 0.0f};
    fb_tree_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_tree_model(&model), (int)FB_STATUS_SUCCESS, "fit simple tree model");
    ASSERT_EQ_INT((int)fb_decision_tree_predict(X, model, 4, 1, predictions), (int)FB_STATUS_SUCCESS, "fb_decision_tree_predict status");
    assert_float_array_close(predictions, expected, 4, 1e-6f, "fb_decision_tree_predict output");
    ASSERT_EQ_INT((int)fb_decision_tree_destroy(model), (int)FB_STATUS_SUCCESS, "destroy predicted tree model");
}

static void test_fb_decision_tree_predict_invalid_args(void) {
    TEST_CASE("fb_decision_tree_predict rejects invalid arguments");

    const float X[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    fb_tree_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_tree_model(&model), (int)FB_STATUS_SUCCESS, "fit simple tree model");
    ASSERT_EQ_INT((int)fb_decision_tree_predict(X, model, 4, 1, NULL), (int)FB_STATUS_INVALID_ARG, "fb_decision_tree_predict rejects null predictions");
    ASSERT_EQ_INT((int)fb_decision_tree_destroy(model), (int)FB_STATUS_SUCCESS, "destroy invalid-predict tree model");
}

int main(void) {
    TEST_SUITE("fb_decision_tree_predict basic");
    reset_test_stats();

    test_fb_decision_tree_predict_applies_shallow_split();
    test_fb_decision_tree_predict_invalid_args();

    print_test_summary("fb_decision_tree_predict basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}