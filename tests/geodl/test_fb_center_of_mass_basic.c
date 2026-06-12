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

static void test_fb_center_of_mass_weighted_example(void) {
    TEST_CASE("fb_center_of_mass returns the weighted center for a tiny closed-form example");

    const float positions[6] = {
        0.0f, 0.0f, 0.0f,
        2.0f, 4.0f, -2.0f
    };
    const float masses[2] = {1.0f, 3.0f};
    const float expected[3] = {1.5f, 3.0f, -1.5f};
    float com[3] = {0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_center_of_mass(positions, masses, 2, com);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_center_of_mass status");
    assert_float_array_close(com, expected, 3, 1e-6f, "fb_center_of_mass output");
}

static void test_fb_center_of_mass_invalid_args(void) {
    TEST_CASE("fb_center_of_mass rejects invalid arguments");

    const float positions[3] = {0.0f, 0.0f, 0.0f};
    float com[3] = {0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_center_of_mass(NULL, NULL, 1, com),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_center_of_mass rejects NULL positions");
    ASSERT_EQ_INT((int)fb_center_of_mass(positions, NULL, 0, com),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_center_of_mass rejects non-positive atom count");
    ASSERT_EQ_INT((int)fb_center_of_mass(positions, NULL, 1, NULL),
                  (int)FB_STATUS_INVALID_ARG,
                  "fb_center_of_mass rejects NULL output");
}

int main(void) {
    TEST_SUITE("fb_center_of_mass basic");
    reset_test_stats();

    test_fb_center_of_mass_weighted_example();
    test_fb_center_of_mass_invalid_args();

    print_test_summary("fb_center_of_mass basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}