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

static void test_fb_spherical_harmonics_rejects_invalid_args(void) {
    TEST_CASE("fb_spherical_harmonics rejects invalid arguments");

    const float positions[3] = {0.0f, 0.0f, 1.0f};
    float y_lm[4] = {0.0f};

    ASSERT_EQ_INT((int)fb_spherical_harmonics(-1, positions, 1, y_lm),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spherical_harmonics rejects negative l_max");
    ASSERT_EQ_INT((int)fb_spherical_harmonics(1, NULL, 1, y_lm),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spherical_harmonics rejects null positions");
    ASSERT_EQ_INT((int)fb_spherical_harmonics(1, positions, 0, y_lm),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spherical_harmonics rejects nonpositive point count");
    ASSERT_EQ_INT((int)fb_spherical_harmonics(1, positions, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_spherical_harmonics rejects null output");
}

static void test_fb_spherical_harmonics_matches_closed_form_on_z_axis(void) {
    TEST_CASE("fb_spherical_harmonics matches the closed form on the positive z axis");

    const float positions[3] = {0.0f, 0.0f, 1.0f};
    float y_lm[9] = {0.0f};
    const float expected[9] = {
        0.2820947918f,
        0.0f,
        0.4886025119f,
        0.0f,
        0.0f,
        0.0f,
        0.6307831305f,
        0.0f,
        0.0f
    };

    ASSERT_EQ_INT((int)fb_spherical_harmonics(2, positions, 1, y_lm),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spherical_harmonics z-axis status");
    assert_float_array_close(y_lm, expected, 9, 1e-5f, "fb_spherical_harmonics z-axis");
}

static void test_fb_spherical_harmonics_zeroes_higher_orders_in_reference_stub(void) {
    TEST_CASE("fb_spherical_harmonics zeroes l>=3 terms in the reference stub");

    const float positions[3] = {1.0f, 1.0f, 1.0f};
    float y_lm[16] = {0.0f};

    ASSERT_EQ_INT((int)fb_spherical_harmonics(3, positions, 1, y_lm),
                  (int)FB_STATUS_SUCCESS,
                  "fb_spherical_harmonics higher-order status");
    for (int idx = 9; idx < 16; ++idx) {
        char label[128];
        snprintf(label, sizeof(label), "fb_spherical_harmonics higher-order[%d]", idx);
        ASSERT_EQ_FLT(y_lm[idx], 0.0f, 1e-6f, label);
    }
}

int main(void) {
    TEST_SUITE("fb_spherical_harmonics basic");
    reset_test_stats();

    test_fb_spherical_harmonics_rejects_invalid_args();
    test_fb_spherical_harmonics_matches_closed_form_on_z_axis();
    test_fb_spherical_harmonics_zeroes_higher_orders_in_reference_stub();

    print_test_summary("fb_spherical_harmonics basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}