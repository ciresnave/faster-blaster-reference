#include "fb_stats.h"
#include "test_common.h"

static void test_fb_pca_kernel_fit_rejects_invalid_args(void) {
    TEST_SUITE("fb_pca_kernel_fit basic");
    TEST_CASE("fb_pca_kernel_fit rejects invalid arguments");

    const float data[6] = {0.0f, 0.0f,
                           1.0f, 0.0f,
                           0.0f, 1.0f};
    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fb_pca_kernel_fit(NULL, 3, 2, 2, 1.0f, &model), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_kernel_fit rejects null data");
    ASSERT_EQ_INT((int)fb_pca_kernel_fit(data, 3, 2, 2, 1.0f, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_kernel_fit rejects null model output");
    ASSERT_EQ_INT((int)fb_pca_kernel_fit(data, 0, 2, 2, 1.0f, &model), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_kernel_fit rejects nonpositive sample count");
    ASSERT_EQ_INT((int)fb_pca_kernel_fit(data, 3, 0, 2, 1.0f, &model), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_kernel_fit rejects nonpositive feature count");
    ASSERT_EQ_INT((int)fb_pca_kernel_fit(data, 3, 2, 0, 1.0f, &model), (int)FB_STATUS_INVALID_ARG,
                  "fb_pca_kernel_fit rejects nonpositive component count");
}

static void test_fb_pca_kernel_fit_builds_model_with_normalized_variance_ratios(void) {
    TEST_CASE("fb_pca_kernel_fit builds a usable model with normalized variance ratios");

    const float data[6] = {0.0f, 0.0f,
                           1.0f, 0.0f,
                           0.0f, 1.0f};
    float variances[2] = {0.0f, 0.0f};
    fb_pca_model_t *model = NULL;
    float ratio_sum;

    ASSERT_EQ_INT((int)fb_pca_kernel_fit(data, 3, 2, 2, 1.0f, &model), (int)FB_STATUS_SUCCESS,
                  "fb_pca_kernel_fit status");
    ASSERT_TRUE(model != NULL, "fb_pca_kernel_fit returns model");
    ASSERT_EQ_INT((int)fb_pca_explained_variance(model, variances, 2), (int)FB_STATUS_SUCCESS,
                  "fb_pca_kernel_fit explained variance status");

    ASSERT_TRUE(variances[0] >= 0.0f, "first kernel PCA variance ratio nonnegative");
    ASSERT_TRUE(variances[1] >= 0.0f, "second kernel PCA variance ratio nonnegative");
    ratio_sum = variances[0] + variances[1];
    ASSERT_EQ_FLT(ratio_sum, 1.0f, 1e-4f, "kernel PCA variance ratios sum to one");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "destroy kernel PCA model");
}

int main(void) {
    reset_test_stats();
    test_fb_pca_kernel_fit_rejects_invalid_args();
    test_fb_pca_kernel_fit_builds_model_with_normalized_variance_ratios();
    print_test_summary("fb_pca_kernel_fit basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}