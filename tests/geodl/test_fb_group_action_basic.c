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

static void test_fb_group_action_applies_matrix_to_each_feature_vector(void) {
    TEST_CASE("fb_group_action applies a simple permutation matrix to each feature vector");

    const float features[4] = {
        1.0f, 2.0f,
        3.0f, 4.0f
    };
    const float group_element[4] = {
        0.0f, 1.0f,
        1.0f, 0.0f
    };
    const float expected[4] = {
        2.0f, 1.0f,
        4.0f, 3.0f
    };
    float transformed[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_group_action(features, group_element, 2, 2, transformed);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_group_action status");
    assert_float_array_close(transformed, expected, 4, 1e-6f, "fb_group_action output");
}

static void test_fb_group_action_invalid_args(void) {
    TEST_CASE("fb_group_action rejects invalid arguments");

    const float features[2] = {1.0f, 2.0f};
    const float group_element[4] = {
        1.0f, 0.0f,
        0.0f, 1.0f
    };
    float transformed[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_group_action(NULL, group_element, 1, 2, transformed),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_group_action rejects NULL features");
    ASSERT_EQ_INT((int)fb_group_action(features, NULL, 1, 2, transformed),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_group_action rejects NULL group element");
    ASSERT_EQ_INT((int)fb_group_action(features, group_element, 0, 2, transformed),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_group_action rejects non-positive vector count");
    ASSERT_EQ_INT((int)fb_group_action(features, group_element, 1, 0, transformed),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_group_action rejects non-positive feature dimension");
    ASSERT_EQ_INT((int)fb_group_action(features, group_element, 1, 2, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_group_action rejects NULL output");
}

int main(void) {
    TEST_SUITE("fb_group_action basic");
    reset_test_stats();

    test_fb_group_action_applies_matrix_to_each_feature_vector();
    test_fb_group_action_invalid_args();

    print_test_summary("fb_group_action basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}