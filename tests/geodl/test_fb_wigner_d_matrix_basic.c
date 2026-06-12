#include "fb_geodl.h"
#include "test_common.h"

#include <math.h>
#include <stdio.h>

#ifndef FB_TEST_PI
#define FB_TEST_PI 3.14159265358979323846f
#endif

static void assert_float_array_close(const float *actual, const float *expected,
                                     int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void test_fb_wigner_d_matrix_rejects_invalid_args(void) {
    TEST_CASE("fb_wigner_d_matrix rejects invalid arguments");

    float d0 = 0.0f;

    ASSERT_EQ_INT((int)fb_wigner_d_matrix(-1, 0.0f, 0.0f, 0.0f, &d0),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_wigner_d_matrix rejects negative l");
    ASSERT_EQ_INT((int)fb_wigner_d_matrix(0, 0.0f, 0.0f, 0.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_wigner_d_matrix rejects null output");
}

static void test_fb_wigner_d_matrix_returns_scalar_one_for_l0(void) {
    TEST_CASE("fb_wigner_d_matrix returns the scalar identity for l=0");

    float d0 = 0.0f;

    ASSERT_EQ_INT((int)fb_wigner_d_matrix(0, 0.3f, 0.7f, -0.2f, &d0),
                  (int)FB_STATUS_SUCCESS,
                  "fb_wigner_d_matrix l=0 status");
    ASSERT_EQ_FLT(d0, 1.0f, 1e-6f, "fb_wigner_d_matrix l=0 value");
}

static void test_fb_wigner_d_matrix_returns_identity_at_zero_angles_for_l1(void) {
    TEST_CASE("fb_wigner_d_matrix returns the identity at zero Euler angles for l=1");

    float d[9] = {0.0f};
    const float expected[9] = {
        1.0f, 0.0f, 0.0f,
        0.0f, 1.0f, 0.0f,
        0.0f, 0.0f, 1.0f
    };

    ASSERT_EQ_INT((int)fb_wigner_d_matrix(1, 0.0f, 0.0f, 0.0f, d),
                  (int)FB_STATUS_SUCCESS,
                  "fb_wigner_d_matrix l=1 identity status");
    assert_float_array_close(d, expected, 9, 1e-6f, "fb_wigner_d_matrix l=1 identity");
}

static void test_fb_wigner_d_matrix_matches_closed_form_at_beta_pi_over_two_for_l1(void) {
    TEST_CASE("fb_wigner_d_matrix matches the closed form at beta=pi/2 for l=1");

    float d[9] = {0.0f};
    const float sq2 = 0.70710678118654752f;
    const float expected[9] = {
        0.5f, -sq2, 0.5f,
        sq2, 0.0f, -sq2,
        0.5f, sq2, 0.5f
    };

    ASSERT_EQ_INT((int)fb_wigner_d_matrix(1, 0.0f, 0.5f * FB_TEST_PI, 0.0f, d),
                  (int)FB_STATUS_SUCCESS,
                  "fb_wigner_d_matrix l=1 quarter-turn status");
    assert_float_array_close(d, expected, 9, 1e-5f, "fb_wigner_d_matrix l=1 quarter-turn");
}

static void test_fb_wigner_d_matrix_returns_identity_stub_for_higher_l(void) {
    TEST_CASE("fb_wigner_d_matrix returns the documented identity stub for higher l");

    float d[25] = {0.0f};

    ASSERT_EQ_INT((int)fb_wigner_d_matrix(2, 0.4f, 0.8f, -1.1f, d),
                  (int)FB_STATUS_SUCCESS,
                  "fb_wigner_d_matrix l=2 status");

    for (int row = 0; row < 5; ++row) {
        for (int col = 0; col < 5; ++col) {
            char label[128];
            snprintf(label, sizeof(label), "fb_wigner_d_matrix l=2[%d,%d]", row, col);
            ASSERT_EQ_FLT(d[row * 5 + col], (row == col) ? 1.0f : 0.0f, 1e-6f, label);
        }
    }
}

int main(void) {
    TEST_SUITE("fb_wigner_d_matrix basic");
    reset_test_stats();

    test_fb_wigner_d_matrix_rejects_invalid_args();
    test_fb_wigner_d_matrix_returns_scalar_one_for_l0();
    test_fb_wigner_d_matrix_returns_identity_at_zero_angles_for_l1();
    test_fb_wigner_d_matrix_matches_closed_form_at_beta_pi_over_two_for_l1();
    test_fb_wigner_d_matrix_returns_identity_stub_for_higher_l();

    print_test_summary("fb_wigner_d_matrix basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}