#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_pca_fit_builds_usable_1d_model(void) {
    TEST_CASE("fb_pca_fit builds a usable one-dimensional PCA model");

    const float data[3] = {1.0f, 2.0f, 3.0f};
    const float expected[3] = {-1.0f, 0.0f, 1.0f};
    float transformed[3] = {0.0f, 0.0f, 0.0f};
    fb_pca_model_t *model = NULL;

    fb_status_t status = fb_pca_fit(data, 3, 1, 1, &model);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_pca_fit status");
    ASSERT_TRUE(model != NULL, "fb_pca_fit returns model");
    ASSERT_EQ_INT((int)fb_pca_transform(data, model, 3, transformed), (int)FB_STATUS_SUCCESS, "fb_pca_fit transform check");
    assert_float_array_close(transformed, expected, 3, 1e-6f, "fb_pca_fit transform output");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "fb_pca_destroy fitted model");
}

static void test_fb_pca_fit_invalid_args(void) {
    TEST_CASE("fb_pca_fit rejects invalid arguments");

    const float data[3] = {1.0f, 2.0f, 3.0f};

    ASSERT_EQ_INT((int)fb_pca_fit(data, 3, 1, 1, NULL), (int)FB_STATUS_INVALID_ARG, "fb_pca_fit rejects null model output");
}

int main(void) {
    TEST_SUITE("fb_pca_fit basic");
    reset_test_stats();

    test_fb_pca_fit_builds_usable_1d_model();
    test_fb_pca_fit_invalid_args();

    print_test_summary("fb_pca_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}