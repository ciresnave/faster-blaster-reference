#include "fb_stats.h"
#include "test_common.h"

static void test_fb_pca_destroy_rejects_null_model(void) {
    TEST_SUITE("fb_pca_destroy basic");
    TEST_CASE("fb_pca_destroy rejects null model");

    ASSERT_EQ_INT((int)fb_pca_destroy(NULL), (int)FB_STATUS_INVALID_ARG, "fb_pca_destroy rejects null model");
}

static void test_fb_pca_destroy_releases_fitted_model(void) {
    TEST_CASE("fb_pca_destroy releases a fitted PCA model");

    const float data[3] = {1.0f, 2.0f, 3.0f};
    fb_pca_model_t *model = NULL;

    ASSERT_EQ_INT((int)fb_pca_fit(data, 3, 1, 1, &model), (int)FB_STATUS_SUCCESS, "fb_pca_fit status");
    ASSERT_TRUE(model != NULL, "fb_pca_fit returns model for destroy test");
    ASSERT_EQ_INT((int)fb_pca_destroy(model), (int)FB_STATUS_SUCCESS, "fb_pca_destroy fitted model");
}

int main(void) {
    reset_test_stats();
    test_fb_pca_destroy_rejects_null_model();
    test_fb_pca_destroy_releases_fitted_model();
    print_test_summary("fb_pca_destroy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}