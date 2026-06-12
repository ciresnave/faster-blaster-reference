#include "fb_geodl.h"
#include "test_common.h"

#include <math.h>
#include <stdio.h>

static void assert_float_array_close(const float *actual, const float *expected,
                                     int n, float tol, const char *name) {
    for (int i = 0; i < n; ++i) {
        char label[128];
        snprintf(label, sizeof(label), "%s[%d]", name, i);
        ASSERT_EQ_FLT(actual[i], expected[i], tol, label);
    }
}

static void test_fb_radial_basis_functions_two_distance_closed_form_case(void) {
    TEST_CASE("fb_radial_basis_functions evaluates Gaussian basis values at two deterministic centers");

    const float distances[2] = {0.5f, 1.5f};
    const float expected[4] = {
        1.0f, expf(-1.0f),
        expf(-1.0f), 1.0f
    };
    float rbf[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_radial_basis_functions(distances, 2, 2, 2.0f, rbf);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS,
                  "fb_radial_basis_functions status");
    assert_float_array_close(rbf, expected, 4, 1e-6f,
                             "fb_radial_basis_functions output");
}

static void test_fb_radial_basis_functions_invalid_args(void) {
    TEST_CASE("fb_radial_basis_functions rejects invalid arguments");

    const float distances[2] = {0.25f, 0.75f};
    float rbf[4] = {0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_radial_basis_functions(NULL, 2, 2, 1.0f, rbf),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_radial_basis_functions rejects NULL distances");
    ASSERT_EQ_INT((int)fb_radial_basis_functions(distances, 2, 2, 1.0f, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_radial_basis_functions rejects NULL output");
    ASSERT_EQ_INT((int)fb_radial_basis_functions(distances, 0, 2, 1.0f, rbf),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_radial_basis_functions rejects non-positive distance count");
    ASSERT_EQ_INT((int)fb_radial_basis_functions(distances, 2, 0, 1.0f, rbf),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_radial_basis_functions rejects non-positive basis count");
    ASSERT_EQ_INT((int)fb_radial_basis_functions(distances, 2, 2, 0.0f, rbf),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_radial_basis_functions rejects non-positive cutoff");
}

int main(void) {
    TEST_SUITE("fb_radial_basis_functions basic");
    reset_test_stats();

    test_fb_radial_basis_functions_two_distance_closed_form_case();
    test_fb_radial_basis_functions_invalid_args();

    print_test_summary("fb_radial_basis_functions basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}