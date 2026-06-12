#include "fb_chem.h"
#include "test_common.h"

#include "test_chem_helpers.h"

static void test_fb_dftd3_dispersion_forces_match_finite_difference_force(void) {
    TEST_CASE("fb_dftd3_dispersion_forces matches the attractive two-atom force");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const int atomic_numbers[2] = {6, 6};
    const float c6_params[4] = {64.0f, 64.0f, 64.0f, 64.0f};
    const float expected_force = 12288.0f / 4225.0f;
    const float expected[6] = {expected_force, 0.0f, 0.0f, -expected_force, 0.0f, 0.0f};
    float forces[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};

    fb_status_t status = fb_dftd3_dispersion_forces(positions, atomic_numbers, 2, c6_params, forces);

    ASSERT_EQ_INT((int)status, (int)FB_STATUS_SUCCESS, "fb_dftd3_dispersion_forces status");
    assert_float_array_close(forces, expected, 6, 5e-2f, "fb_dftd3_dispersion_forces output");
}

static void test_fb_dftd3_dispersion_forces_invalid_args(void) {
    TEST_CASE("fb_dftd3_dispersion_forces rejects invalid arguments");

    const float positions[6] = {0.0f, 0.0f, 0.0f, 2.0f, 0.0f, 0.0f};
    const int atomic_numbers[2] = {6, 6};
    const float c6_params[4] = {64.0f, 64.0f, 64.0f, 64.0f};

    ASSERT_EQ_INT((int)fb_dftd3_dispersion_forces(positions, atomic_numbers, 2, c6_params, NULL), (int)FB_STATUS_INVALID_ARG, "fb_dftd3_dispersion_forces rejects null forces");
}

int main(void) {
    TEST_SUITE("fb_dftd3_dispersion_forces basic");
    reset_test_stats();

    test_fb_dftd3_dispersion_forces_match_finite_difference_force();
    test_fb_dftd3_dispersion_forces_invalid_args();

    print_test_summary("fb_dftd3_dispersion_forces basic");
    return (global_stats.failed_tests == 0) ? 0 : 1;
}