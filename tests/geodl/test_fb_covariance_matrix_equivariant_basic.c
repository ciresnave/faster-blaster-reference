#include "fb_geodl.h"
#include "test_common.h"

#include <stdio.h>

static void assert_float_array_close(const float *actual, const float *expected, int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void test_fb_covariance_matrix_equivariant_two_point_line(void) {
    TEST_CASE("fb_covariance_matrix_equivariant returns the centered covariance for two points on the x-axis");

    const float positions[6] = {
        0.0f, 0.0f, 0.0f,
        2.0f, 0.0f, 0.0f
    };
    const float expected[9] = {
        1.0f, 0.0f, 0.0f,
        0.0f, 0.0f, 0.0f,
        0.0f, 0.0f, 0.0f
    };
    float cov_matrix[9] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_covariance_matrix_equivariant(positions, 2, cov_matrix);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_covariance_matrix_equivariant status");
    assert_float_array_close(cov_matrix, expected, 9, 1e-6f, "fb_covariance_matrix_equivariant output");
}

static void test_fb_covariance_matrix_equivariant_invalid_args(void) {
    TEST_CASE("fb_covariance_matrix_equivariant rejects invalid arguments");

    const float positions[3] = {0.0f, 0.0f, 0.0f};
    float cov_matrix[9] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_covariance_matrix_equivariant(positions, 0, cov_matrix), (int)FB_STATUS_INVALID_ARG, "fb_covariance_matrix_equivariant rejects non-positive atom count");
}

int main(void) {
    TEST_SUITE("fb_covariance_matrix_equivariant basic");
    reset_test_stats();

    test_fb_covariance_matrix_equivariant_two_point_line();
    test_fb_covariance_matrix_equivariant_invalid_args();

    print_test_summary("fb_covariance_matrix_equivariant basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}