#include "fb_stats.h"
#include "test_common.h"

static void test_fb_random_forest_fit_builds_destroyable_ensemble(void) {
    TEST_CASE("fb_random_forest_fit builds a destroyable shallow ensemble");

    const float X[4] = {0.0f, 1.0f, 2.0f, 3.0f};
    const float y[4] = {0.0f, 0.0f, 1.0f, 1.0f};
    fb_tree_model_t *model = NULL;

    ASSERT_EQ_INT((int)fb_random_forest_fit(X, y, 4, 1, 3, 2, &model),
                  (int)FB_STATUS_SUCCESS,
                  "fb_random_forest_fit status");
    ASSERT_TRUE(model != NULL, "fb_random_forest_fit returns a model");
    ASSERT_EQ_INT((int)fb_decision_tree_destroy(model),
                  (int)FB_STATUS_SUCCESS,
                  "fb_decision_tree_destroy random-forest model");
}

static void test_fb_random_forest_fit_invalid_args(void) {
    TEST_CASE("fb_random_forest_fit rejects invalid arguments");

    const float X[1] = {0.0f};
    const float y[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_random_forest_fit(X, y, 1, 1, 1, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_random_forest_fit rejects null model output");
}

int main(void) {
    TEST_SUITE("fb_random_forest_fit basic");
    reset_test_stats();

    test_fb_random_forest_fit_builds_destroyable_ensemble();
    test_fb_random_forest_fit_invalid_args();

    print_test_summary("fb_random_forest_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}