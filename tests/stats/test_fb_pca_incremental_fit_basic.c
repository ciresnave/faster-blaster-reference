#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_pca_incremental_fit_rejects_invalid_args(void) {
    TEST_SUITE("fb_pca_incremental_fit basic");
    TEST_CASE("fb_pca_incremental_fit rejects invalid arguments");

    const float data[3] = {1.0f, 2.0f, 3.0f};
    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fb_pca_incremental_fit(NULL, 3, 1, 1, 2, &model), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_incremental_fit rejects null data");
    ASSERT_EQ_INT((int)fb_pca_incremental_fit(data, 3, 1, 1, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_incremental_fit rejects null model output");
    ASSERT_EQ_INT((int)fb_pca_incremental_fit(data, 0, 1, 1, 2, &model), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_incremental_fit rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_pca_incremental_fit(data, 3, 0, 1, 2, &model), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_incremental_fit rejects nonpositive feature count");
    ASSERT_EQ_INT((int)fb_pca_incremental_fit(data, 3, 1, 0, 2, &model), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_incremental_fit rejects nonpositive component count");
}

static void test_fb_pca_incremental_fit_matches_1d_full_fit_behavior(void) {
    TEST_CASE("fb_pca_incremental_fit preserves the 1d centered projection");

    const float data[3] = {1.0f, 2.0f, 3.0f};
    const float expected[3] = {-1.0f, 0.0f, 1.0f};
    float transformed[3] = {0.0f, 0.0f, 0.0f};
    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fb_pca_incremental_fit(data, 3, 1, 1, 2, &model), (int)FB_STATUS_SUCCESS,
                  "fb_pca_incremental_fit status");
    ASSERT_TRUE(model != NULL, "fb_pca_incremental_fit returns model");
    ASSERT_EQ_INT((int)fb_pca_transform(data, model, 3, transformed), (int)FB_STATUS_SUCCESS,
                  "fb_pca_incremental_fit transform check");
    assert_float_array_close(transformed, expected, 3, 1e-6f, "fb_pca_incremental_fit transform output");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "destroy incremental PCA model");
}

int main(void) {
    reset_test_stats();
    test_fb_pca_incremental_fit_rejects_invalid_args();
    test_fb_pca_incremental_fit_matches_1d_full_fit_behavior();
    print_test_summary("fb_pca_incremental_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}