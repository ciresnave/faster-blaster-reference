#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_pca_transform_centers_and_projects_1d_data(void) {
    TEST_CASE("fb_pca_transform centers and projects one-dimensional data");

    const float data[3] = {1.0f, 2.0f, 3.0f};
    const float expected[3] = {-1.0f, 0.0f, 1.0f};
    float transformed[3] = {0.0f, 0.0f, 0.0f};
    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_pca_model(&model), (int)FB_STATUS_SUCCESS, "fit simple PCA model");
    ASSERT_EQ_INT((int)fb_pca_transform(data, model, 3, transformed), (int)FB_STATUS_SUCCESS, "fb_pca_transform status");
    assert_float_array_close(transformed, expected, 3, 1e-6f, "fb_pca_transform output");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "destroy transformed PCA model");
}

static void test_fb_pca_transform_invalid_args(void) {
    TEST_CASE("fb_pca_transform rejects invalid arguments");

    const float data[3] = {1.0f, 2.0f, 3.0f};
    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_pca_model(&model), (int)FB_STATUS_SUCCESS, "fit simple PCA model");
    ASSERT_EQ_INT((int)fb_pca_transform(data, model, 3, NULL), (int)FB_STATUS_INVALID_ARG, "fb_pca_transform rejects null output");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "destroy invalid-transform PCA model");
}

int main(void) {
    TEST_SUITE("fb_pca_transform basic");
    reset_test_stats();

    test_fb_pca_transform_centers_and_projects_1d_data();
    test_fb_pca_transform_invalid_args();

    print_test_summary("fb_pca_transform basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}