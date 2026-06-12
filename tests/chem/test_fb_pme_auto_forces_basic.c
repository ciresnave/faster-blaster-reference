#include "fb_chem.h"
#include "test_common.h"

#include "test_chem_helpers.h"

static void test_fb_pme_auto_forces_match_fixed_reference_parameters(void) {
    TEST_CASE("fb_pme_auto_forces matches the fixed reference auto path");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    const float cell[9] = {
        10.0f, 0.0f, 0.0f,
        0.0f, 10.0f, 0.0f,
        0.0f, 0.0f, 10.0f
    };
    float expected[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    float actual[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    ASSERT_EQ_INT((int)fb_ewald_forces(positions, charges, 2, cell, 0.3f, 8, expected), (int)FB_STATUS_SUCCESS, "fb_ewald_forces reference status");
    ASSERT_EQ_INT((int)fb_pme_auto_forces(positions, charges, 2, cell, 1e-5f, actual), (int)FB_STATUS_SUCCESS, "fb_pme_auto_forces status");
    assert_float_array_close(actual, expected, 6, 1e-6f, "fb_pme_auto_forces output");
    ASSERT_EQ_FLT(actual[0] + actual[3], 0.0f, 1e-3f, "fb_pme_auto_forces action-reaction in x");
}

static void test_fb_pme_auto_forces_invalid_args(void) {
    TEST_CASE("fb_pme_auto_forces rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    const float cell[9] = {
        10.0f, 0.0f, 0.0f,
        0.0f, 10.0f, 0.0f,
        0.0f, 0.0f, 10.0f
    };

    ASSERT_EQ_INT((int)fb_pme_auto_forces(positions, charges, 2, cell, 1e-5f, NULL), (int)FB_STATUS_INVALID_ARG, "fb_pme_auto_forces rejects null forces");
}

int main(void) {
    TEST_SUITE("fb_pme_auto_forces basic");
    reset_test_stats();

    test_fb_pme_auto_forces_match_fixed_reference_parameters();
    test_fb_pme_auto_forces_invalid_args();

    print_test_summary("fb_pme_auto_forces basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}