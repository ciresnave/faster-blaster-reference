#include "fb_chem.h"
#include "test_common.h"

static void test_fb_pme_auto_energy_matches_fixed_reference_parameters(void) {
    TEST_CASE("fb_pme_auto_energy matches the fixed reference auto path");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};
    const float cell[9] = {
        10.0f, 0.0f, 0.0f,
        0.0f, 10.0f, 0.0f,
        0.0f, 0.0f, 10.0f
    };
    float expected = 0.0f;
    float actual = 0.0f;

    ASSERT_EQ_INT((int)fb_ewald_energy(positions, charges, 2, cell, 0.3f, 8, &expected), (int)FB_STATUS_SUCCESS, "fb_ewald_energy reference status");
    ASSERT_EQ_INT((int)fb_pme_auto_energy(positions, charges, 2, cell, 1e-5f, &actual), (int)FB_STATUS_SUCCESS, "fb_pme_auto_energy status");
    ASSERT_EQ_FLT(actual, expected, 1e-6f, "fb_pme_auto_energy output");
}

static void test_fb_pme_auto_energy_invalid_args(void) {
    TEST_CASE("fb_pme_auto_energy rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f};
    const float charges[2] = {1.0f, -1.0f};

    ASSERT_EQ_INT((int)fb_pme_auto_energy(positions, charges, 2, NULL, 1e-5f, NULL), (int)FB_STATUS_INVALID_ARG, "fb_pme_auto_energy rejects null cell and energy");
}

int main(void) {
    TEST_SUITE("fb_pme_auto_energy basic");
    reset_test_stats();

    test_fb_pme_auto_energy_matches_fixed_reference_parameters();
    test_fb_pme_auto_energy_invalid_args();

    print_test_summary("fb_pme_auto_energy basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}