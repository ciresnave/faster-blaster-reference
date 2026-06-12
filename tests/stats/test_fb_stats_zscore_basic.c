#include "fb_stats.h"
#include "test_common.h"

#include <math.h>

static void assert_vector_close(const float *actual, const float *expected, int n,
                                float tolerance, const char *label_prefix) {
    for (int i = 0; i < n; i++) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", label_prefix, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tolerance, label);
    }
}

static void test_fb_stats_zscore_numeric_case(void) {
    TEST_CASE("fb_stats_zscore computes sample z-scores");

    float data[4] = {0.0F, 1.0F, 2.0F, 3.0F};
    float zscores[4] = {0.0F, 0.0F, 0.0F, 0.0F};
    float sigma = sqrtf(5.0F / 3.0F);
    float expected[4] = {
        -1.5F / sigma,
        -0.5F / sigma,
         0.5F / sigma,
         1.5F / sigma
    };

    ASSERT_EQ_INT((int)fb_stats_zscore(data, 4, zscores), (int)FB_STATUS_SUCCESS,
                  "fb_stats_zscore numeric status");
    assert_vector_close(zscores, expected, 4, 1e-5F, "fb_stats_zscore numeric");
}

static void test_fb_stats_zscore_boundary_cases(void) {
    TEST_CASE("fb_stats_zscore handles zero-variance and singleton inputs");

    float constant_data[3] = {5.0F, 5.0F, 5.0F};
    float constant_z[3] = {1.0F, 1.0F, 1.0F};
    float singleton_data[1] = {9.0F};
    float singleton_z[1] = {1.0F};
    float zeros3[3] = {0.0F, 0.0F, 0.0F};
    float zeros1[1] = {0.0F};

    ASSERT_EQ_INT((int)fb_stats_zscore(constant_data, 3, constant_z), (int)FB_STATUS_SUCCESS,
                  "fb_stats_zscore constant-data status");
    assert_vector_close(constant_z, zeros3, 3, 1e-6F, "fb_stats_zscore constant-data");

    ASSERT_EQ_INT((int)fb_stats_zscore(singleton_data, 1, singleton_z), (int)FB_STATUS_SUCCESS,
                  "fb_stats_zscore singleton status");
    assert_vector_close(singleton_z, zeros1, 1, 1e-6F, "fb_stats_zscore singleton");
}

static void test_fb_stats_zscore_invalid_args(void) {
    TEST_CASE("fb_stats_zscore rejects invalid arguments");

    float data[2] = {1.0F, 2.0F};
    float zscores[2] = {0.0F, 0.0F};

    ASSERT_EQ_INT((int)fb_stats_zscore(NULL, 2, zscores), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_zscore rejects NULL data");
    ASSERT_EQ_INT((int)fb_stats_zscore(data, 2, NULL), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_zscore rejects NULL result");
    ASSERT_EQ_INT((int)fb_stats_zscore(data, 0, zscores), (int)FB_STATUS_INVALID_ARG,
                  "fb_stats_zscore rejects nonpositive length");
}

int main(void) {
    TEST_SUITE("fb_stats_zscore_basic");
    test_fb_stats_zscore_numeric_case();
    test_fb_stats_zscore_boundary_cases();
    test_fb_stats_zscore_invalid_args();
    print_test_summary("fb_stats_zscore_basic");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
