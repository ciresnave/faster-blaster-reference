#include "fb_stats.h"
#include "test_common.h"

#include "test_stats_ml_helpers.h"

static void test_fb_pca_fit_transform_matches_centered_1d_projection(void) {
    TEST_CASE("fb_pca_fit_transform matches the centered one-dimensional projection");

    const float data[3] = {1.0f, 2.0f, 3.0f};
    const float expected[3] = {-1.0f, 0.0f, 1.0f};
    float transformed[3] = {0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_pca_fit_transform(data, 3, 1, 1, transformed);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_pca_fit_transform status");
    assert_float_array_close(transformed, expected, 3, 1e-6f, "fb_pca_fit_transform output");
}

static void test_fb_pca_fit_transform_invalid_args(void) {
    TEST_CASE("fb_pca_fit_transform rejects invalid arguments");

    const float data[3] = {1.0f, 2.0f, 3.0f};

    ASSERT_EQ_INT((int)fb_pca_fit_transform(data, 3, 1, 1, NULL), (int)FB_STATUS_INVALID_ARG, "fb_pca_fit_transform rejects null output");
}

int main(void) {
    TEST_SUITE("fb_pca_fit_transform basic");
    reset_test_stats();

    test_fb_pca_fit_transform_matches_centered_1d_projection();
    test_fb_pca_fit_transform_invalid_args();

    print_test_summary("fb_pca_fit_transform basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}