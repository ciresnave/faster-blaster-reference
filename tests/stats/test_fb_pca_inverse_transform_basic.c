#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_pca_inverse_transform_reconstructs_1d_data(void) {
    TEST_CASE("fb_pca_inverse_transform reconstructs one-dimensional data from the single component");

    const float transformed[3] = {-1.0f, 0.0f, 1.0f};
    const float expected[3] = {1.0f, 2.0f, 3.0f};
    float reconstructed[3] = {0.0f, 0.0f, 0.0f};
    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_pca_model(&model), (int)FB_STATUS_SUCCESS, "fit simple PCA model");
    ASSERT_EQ_INT((int)fb_pca_inverse_transform(transformed, model, 3, reconstructed), (int)FB_STATUS_SUCCESS, "fb_pca_inverse_transform status");
    assert_float_array_close(reconstructed, expected, 3, 1e-6f, "fb_pca_inverse_transform output");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "destroy inverse-transform PCA model");
}

static void test_fb_pca_inverse_transform_invalid_args(void) {
    TEST_CASE("fb_pca_inverse_transform rejects invalid arguments");

    const float transformed[3] = {-1.0f, 0.0f, 1.0f};
    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_pca_model(&model), (int)FB_STATUS_SUCCESS, "fit simple PCA model");
    ASSERT_EQ_INT((int)fb_pca_inverse_transform(transformed, model, 3, NULL), (int)FB_STATUS_INVALID_ARG, "fb_pca_inverse_transform rejects null output");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "destroy invalid-inverse PCA model");
}

int main(void) {
    TEST_SUITE("fb_pca_inverse_transform basic");
    reset_test_stats();

    test_fb_pca_inverse_transform_reconstructs_1d_data();
    test_fb_pca_inverse_transform_invalid_args();

    print_test_summary("fb_pca_inverse_transform basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}