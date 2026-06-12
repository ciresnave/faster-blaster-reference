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

static void test_fb_clebsch_gordan_coefficients_rejects_invalid_args(void) {
    TEST_CASE("fb_clebsch_gordan_coefficients rejects invalid arguments");

    float coeffs[1] = {0.0f};

    ASSERT_EQ_INT((int)fb_clebsch_gordan_coefficients(-1, 0, 0, coeffs),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_clebsch_gordan_coefficients rejects negative l1");
    ASSERT_EQ_INT((int)fb_clebsch_gordan_coefficients(0, -1, 0, coeffs),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_clebsch_gordan_coefficients rejects negative l2");
    ASSERT_EQ_INT((int)fb_clebsch_gordan_coefficients(0, 0, -1, coeffs),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_clebsch_gordan_coefficients rejects negative l3");
    ASSERT_EQ_INT((int)fb_clebsch_gordan_coefficients(0, 0, 0, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_clebsch_gordan_coefficients rejects null output");
}

static void test_fb_clebsch_gordan_coefficients_zeroes_invalid_triangle_couplings(void) {
    TEST_CASE("fb_clebsch_gordan_coefficients zeroes couplings outside the triangle rule");

    float coeffs[3] = {1.0f, 1.0f, 1.0f};
    const float expected[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_clebsch_gordan_coefficients(0, 0, 1, coeffs),
                  (int)FB_STATUS_SUCCESS,
                  "fb_clebsch_gordan_coefficients triangle-rule status");
    assert_float_array_close(coeffs, expected, 3, 1e-6f, "fb_clebsch_gordan_coefficients triangle-rule");
}

static void test_fb_clebsch_gordan_coefficients_returns_known_low_order_coefficients(void) {
    TEST_CASE("fb_clebsch_gordan_coefficients returns known low-order coefficients");

    float trivial[1] = {0.0f};
    float coeffs[9] = {0.0f};
    const float c = 0.5773502692f;
    const float expected[9] = {
        0.0f, 0.0f, -c,
        0.0f, c, 0.0f,
        -c, 0.0f, 0.0f
    };

    ASSERT_EQ_INT((int)fb_clebsch_gordan_coefficients(0, 0, 0, trivial),
                  (int)FB_STATUS_SUCCESS,
                  "fb_clebsch_gordan_coefficients scalar status");
    ASSERT_EQ_FLT(trivial[0], 1.0f, 1e-6f, "fb_clebsch_gordan_coefficients scalar coefficient");

    ASSERT_EQ_INT((int)fb_clebsch_gordan_coefficients(1, 1, 0, coeffs),
                  (int)FB_STATUS_SUCCESS,
                  "fb_clebsch_gordan_coefficients l=1 coupling status");
    assert_float_array_close(coeffs, expected, 9, 1e-5f, "fb_clebsch_gordan_coefficients l=1 coupling");
}

int main(void) {
    TEST_SUITE("fb_clebsch_gordan_coefficients basic");
    reset_test_stats();

    test_fb_clebsch_gordan_coefficients_rejects_invalid_args();
    test_fb_clebsch_gordan_coefficients_zeroes_invalid_triangle_couplings();
    test_fb_clebsch_gordan_coefficients_returns_known_low_order_coefficients();

    print_test_summary("fb_clebsch_gordan_coefficients basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}