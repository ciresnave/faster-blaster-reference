#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_decision_tree_fit_builds_model(void) {
    TEST_CASE("fb_decision_tree_fit builds a shallow split model");

    fb_tree_model_t *model = NULL;

    fb_status_t status = fit_simple_tree_model(&model);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_decision_tree_fit status");
    ASSERT_TRUE(model != NULL, "fb_decision_tree_fit returns model");
    ASSERT_EQ_INT((int)fb_decision_tree_destroy(model), (int)FB_STATUS_SUCCESS, "fb_decision_tree_destroy fitted model");
}

static void test_fb_decision_tree_fit_invalid_args(void) {
    TEST_CASE("fb_decision_tree_fit rejects invalid arguments");

    const float X[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float y[4] = {0.0f, 0.0f, 1.0f, 1.0f};

    ASSERT_EQ_INT((int)fb_decision_tree_fit(X, y, 4, 1, 2, 2, NULL), (int)FB_STATUS_INVALID_ARG, "fb_decision_tree_fit rejects null model output");
}

int main(void) {
    TEST_SUITE("fb_decision_tree_fit basic");
    reset_test_stats();

    test_fb_decision_tree_fit_builds_model();
    test_fb_decision_tree_fit_invalid_args();

    print_test_summary("fb_decision_tree_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}