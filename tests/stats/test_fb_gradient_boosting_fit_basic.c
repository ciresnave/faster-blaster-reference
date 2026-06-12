#include "fb_stats.h"
#include "test_common.h"

static void test_fb_gradient_boosting_fit_rejects_invalid_args(void) {
    TEST_SUITE("fb_gradient_boosting_fit basic");
    TEST_CASE("fb_gradient_boosting_fit rejects invalid arguments");

    const float X[10] = {0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f, 0.5f, 0.5f};
    const float y[5] = {0.0f, 1.0f, 1.0f, 0.0f, 1.0f};
    fb_tree_model_t *model = NULL;

    ASSERT_EQ_INT((int)fb_gradient_boosting_fit(NULL, y, 5, 2, 3, 0.1f, 2, &model),
                  (int)FB_STATUS_INVALID_ARG, "fb_gradient_boosting_fit rejects null X");
    ASSERT_EQ_INT((int)fb_gradient_boosting_fit(X, NULL, 5, 2, 3, 0.1f, 2, &model),
                  (int)FB_STATUS_INVALID_ARG, "fb_gradient_boosting_fit rejects null y");
    ASSERT_EQ_INT((int)fb_gradient_boosting_fit(X, y, 5, 2, 0, 0.1f, 2, &model),
                  (int)FB_STATUS_INVALID_ARG, "fb_gradient_boosting_fit rejects nonpositive estimator count");
    ASSERT_EQ_INT((int)fb_gradient_boosting_fit(X, y, 5, 2, 3, 0.1f, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG, "fb_gradient_boosting_fit rejects null model output");
}

static void test_fb_gradient_boosting_fit_builds_destroyable_model(void) {
    TEST_CASE("fb_gradient_boosting_fit builds a destroyable ensemble model");

    const float X[10] = {0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 1.0f, 1.0f, 1.0f, 0.5f, 0.5f};
    const float y[5] = {0.0f, 1.0f, 1.0f, 0.0f, 1.0f};
    fb_tree_model_t *model = NULL;

    ASSERT_EQ_INT((int)fb_gradient_boosting_fit(X, y, 5, 2, 3, 0.1f, 2, &model),
                  (int)FB_STATUS_SUCCESS, "fb_gradient_boosting_fit status");
    ASSERT_TRUE(model != NULL, "fb_gradient_boosting_fit returns model");
    ASSERT_EQ_INT((int)fb_decision_tree_destroy(model), (int)FB_STATUS_SUCCESS,
                  "fb_gradient_boosting_fit destroy model");
}

int main(void) {
    reset_test_stats();
    test_fb_gradient_boosting_fit_rejects_invalid_args();
    test_fb_gradient_boosting_fit_builds_destroyable_model();
    print_test_summary("fb_gradient_boosting_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}