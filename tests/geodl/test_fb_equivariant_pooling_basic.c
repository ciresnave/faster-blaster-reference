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

static void test_fb_equivariant_pooling_rejects_invalid_args(void) {
    TEST_CASE("fb_equivariant_pooling rejects invalid arguments");

    const float features[2] = {1.0f, 2.0f};
    float pooled[2] = {0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_equivariant_pooling(NULL, NULL, 1, 2, 1, pooled),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_equivariant_pooling rejects null features");
    ASSERT_EQ_INT((int)fb_equivariant_pooling(features, NULL, 0, 2, 1, pooled),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_equivariant_pooling rejects nonpositive atom count");
    ASSERT_EQ_INT((int)fb_equivariant_pooling(features, NULL, 1, 0, 1, pooled),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_equivariant_pooling rejects nonpositive feature dimension");
    ASSERT_EQ_INT((int)fb_equivariant_pooling(features, NULL, 1, 2, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_equivariant_pooling rejects null output");
}

static void test_fb_equivariant_pooling_uses_reference_sum_pooling(void) {
    TEST_CASE("fb_equivariant_pooling uses the reference global sum pooling stub");

    const float features[6] = {
        1.0f, 2.0f,
        3.0f, 4.0f,
        5.0f, 6.0f
    };
    const float positions[9] = {
        0.0f, 0.0f, 0.0f,
        1.0f, 0.0f, 0.0f,
        0.0f, 1.0f, 0.0f
    };
    float pooled[2] = {0.0f, 0.0f};
    const float expected[2] = {9.0f, 12.0f};

    ASSERT_EQ_INT((int)fb_equivariant_pooling(features, positions, 3, 2, 3, pooled),
                  (int)FB_STATUS_SUCCESS,
                  "fb_equivariant_pooling status");
    assert_float_array_close(pooled, expected, 2, 1e-6f, "fb_equivariant_pooling output");
}

static void test_fb_equivariant_pooling_accepts_null_positions_in_reference_stub(void) {
    TEST_CASE("fb_equivariant_pooling ignores positions in the reference stub");

    const float features[4] = {
        2.0f, -1.0f,
        4.0f, 3.0f
    };
    float pooled[2] = {0.0f, 0.0f};
    const float expected[2] = {6.0f, 2.0f};

    ASSERT_EQ_INT((int)fb_equivariant_pooling(features, NULL, 2, 2, 1, pooled),
                  (int)FB_STATUS_SUCCESS,
                  "fb_equivariant_pooling null-position status");
    assert_float_array_close(pooled, expected, 2, 1e-6f, "fb_equivariant_pooling null-position output");
}

int main(void) {
    TEST_SUITE("fb_equivariant_pooling basic");
    reset_test_stats();

    test_fb_equivariant_pooling_rejects_invalid_args();
    test_fb_equivariant_pooling_uses_reference_sum_pooling();
    test_fb_equivariant_pooling_accepts_null_positions_in_reference_stub();

    print_test_summary("fb_equivariant_pooling basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}