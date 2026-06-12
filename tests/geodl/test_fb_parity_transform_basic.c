#include "fb_geodl.h"
#include "test_common.h"

#include <stdio.h>

static void assert_float_array_close(const float *actual, const float *expected,
                                     int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void test_fb_parity_transform_applies_sign_from_parity_bits(void) {
    TEST_CASE("fb_parity_transform negates odd-parity entries and preserves even-parity entries");

    const float features[5] = {2.0f, -3.5f, 4.0f, -1.25f, 0.75f};
    const int parity[5] = {0, 1, 2, -1, 4};
    const float expected[5] = {2.0f, 3.5f, 4.0f, 1.25f, 0.75f};
    float reflected_features[5] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_parity_transform(features, parity, 5, reflected_features);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_parity_transform status");
    assert_float_array_close(reflected_features, expected, 5, 1e-6f,
                             "fb_parity_transform output");
}

static void test_fb_parity_transform_invalid_args(void) {
    TEST_CASE("fb_parity_transform rejects invalid arguments");

    const float features[2] = {1.0f, -1.0f};
    const int parity[2] = {0, 1};
    float reflected_features[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_parity_transform(NULL, parity, 2, reflected_features),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_parity_transform rejects NULL features");
    ASSERT_EQ_INT((int)fb_parity_transform(features, NULL, 2, reflected_features),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_parity_transform rejects NULL parity array");
    ASSERT_EQ_INT((int)fb_parity_transform(features, parity, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_parity_transform rejects NULL output");
    ASSERT_EQ_INT((int)fb_parity_transform(features, parity, 0, reflected_features),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_parity_transform rejects non-positive length");
}

int main(void) {
    TEST_SUITE("fb_parity_transform basic");
    reset_test_stats();

    test_fb_parity_transform_applies_sign_from_parity_bits();
    test_fb_parity_transform_invalid_args();

    print_test_summary("fb_parity_transform basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}