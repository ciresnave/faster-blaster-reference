#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_pca_explained_variance_returns_unit_ratio_for_single_component(void) {
    TEST_CASE("fb_pca_explained_variance returns a unit ratio for the only component");

    const float expected[1] = {1.0f};
    float variances[1] = {0.0f};
    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_pca_model(&model), (int)FB_STATUS_SUCCESS, "fit simple PCA model");
    ASSERT_EQ_INT((int)fb_pca_explained_variance(model, variances, 1), (int)FB_STATUS_SUCCESS, "fb_pca_explained_variance status");
    assert_float_array_close(variances, expected, 1, 1e-6f, "fb_pca_explained_variance output");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "destroy explained-variance PCA model");
}

static void test_fb_pca_explained_variance_invalid_args(void) {
    TEST_CASE("fb_pca_explained_variance rejects invalid arguments");

    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fit_simple_pca_model(&model), (int)FB_STATUS_SUCCESS, "fit simple PCA model");
    ASSERT_EQ_INT((int)fb_pca_explained_variance(model, NULL, 1), (int)FB_STATUS_INVALID_ARG, "fb_pca_explained_variance rejects null output");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "destroy invalid-variance PCA model");
}

int main(void) {
    TEST_SUITE("fb_pca_explained_variance basic");
    reset_test_stats();

    test_fb_pca_explained_variance_returns_unit_ratio_for_single_component();
    test_fb_pca_explained_variance_invalid_args();

    print_test_summary("fb_pca_explained_variance basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}